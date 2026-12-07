#!/usr/bin/env python3
"""Quantify spliced and unspliced RNA-seq evidence for annotated introns.

Spliced evidence comes from exact STAR SJ.out.tab coordinates (unique reads).
Unspliced evidence is counted from unique primary BAM alignments containing a
continuous matched block across the donor or acceptor boundary with a minimum
matched anchor on both sides.  The script processes one reference species at a
time, checkpoints each library, and creates a combined long table.
"""

import argparse
import bisect
import csv
import json
import math
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from pathlib import Path


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
FATAL_FLAGS = 4 | 256 | 512 | 2048  # unmapped, secondary, QC-fail, supplementary


def read_tsv(path):
    with Path(path).expanduser().open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def safe_name(text):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text)


def peak_class(length, p34_low, p34_high, p73_low, p73_high):
    if p34_low <= length <= p34_high:
        return "P34"
    if p73_low <= length <= p73_high:
        return "P73"
    return "OTHER"


def load_introns(path, wanted_species, args):
    by_species = defaultdict(list)
    seen = set()
    conflicts = []
    required = {
        "Species", "Group", "Protein_ID", "Transcript_ID", "Chr", "Strand",
        "Intron_order", "Total_introns", "Intron_start", "Intron_end", "Intron_length",
    }
    with Path(path).expanduser().open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Intron table missing columns: {sorted(missing)}")
        for line_no, row in enumerate(reader, 2):
            species = row["Species"].strip()
            if species not in wanted_species:
                continue
            try:
                start = int(row["Intron_start"])
                end = int(row["Intron_end"])
                length = int(row["Intron_length"])
                order = int(row["Intron_order"])
                total_introns = int(row["Total_introns"])
            except ValueError:
                conflicts.append((line_no, species, row.get("Protein_ID", ""), "INVALID_NUMERIC_FIELD"))
                continue
            if start > end or length != end - start + 1 or row["Strand"] not in {"+", "-"}:
                conflicts.append((line_no, species, row.get("Protein_ID", ""), "INVALID_COORDINATE_OR_STRAND"))
                continue
            intron_id = "{}|{}|{}|{}|{}".format(
                species, row["Protein_ID"], row["Chr"], start, end
            )
            if intron_id in seen:
                conflicts.append((line_no, species, row["Protein_ID"], "DUPLICATE_INTRON_ID"))
                continue
            seen.add(intron_id)
            by_species[species].append({
                "Intron_ID": intron_id,
                "Reference_code": species,
                "Annotation_group": row["Group"],
                "Protein_ID": row["Protein_ID"],
                "Transcript_ID": row["Transcript_ID"],
                "Chr": row["Chr"],
                "Strand": row["Strand"],
                "Intron_order": order,
                "Total_introns": total_introns,
                "Intron_start": start,
                "Intron_end": end,
                "Intron_length": length,
                "Peak_class": peak_class(
                    length, args.peak34_low, args.peak34_high,
                    args.peak73_low, args.peak73_high,
                ),
            })
    return by_species, conflicts


def load_mapping_qc(path):
    rows = read_tsv(path)
    result = {}
    for row in rows:
        key = (row["Species_code"], row["Stage"], row["Library"])
        if key in result:
            raise RuntimeError(f"Duplicate mapping-QC key: {key}")
        result[key] = row
    return result


def load_sj(path):
    """Index STAR junctions by genomic intron coordinates."""
    result = defaultdict(list)
    with Path(path).expanduser().open(encoding="utf-8", errors="replace") as handle:
        for line_no, line in enumerate(handle, 1):
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 9:
                continue
            try:
                start, end = int(fields[1]), int(fields[2])
                strand, motif, annotated = int(fields[3]), int(fields[4]), int(fields[5])
                unique, multi, overhang = int(fields[6]), int(fields[7]), int(fields[8])
            except ValueError:
                continue
            result[(fields[0], start, end)].append({
                "strand": strand, "motif": motif, "annotated": annotated,
                "unique": unique, "multi": multi, "overhang": overhang,
            })
    return result


def choose_sj(records, strand):
    expected = 1 if strand == "+" else 2
    selected = [x for x in records if x["strand"] == expected]
    if not selected:
        selected = [x for x in records if x["strand"] == 0]
    if not selected:
        return {"unique": 0, "multi": 0, "overhang": 0, "annotated": 0, "motif": 0}
    return {
        "unique": sum(x["unique"] for x in selected),
        "multi": sum(x["multi"] for x in selected),
        "overhang": max(x["overhang"] for x in selected),
        "annotated": max(x["annotated"] for x in selected),
        "motif": selected[0]["motif"],
    }


def build_boundary_index(introns):
    links = defaultdict(lambda: defaultdict(list))
    for idx, intron in enumerate(introns):
        # Boundary b lies between b-1 and b in 1-based genomic coordinates.
        left_boundary = intron["Intron_start"]
        right_boundary = intron["Intron_end"] + 1
        if intron["Strand"] == "+":
            donor_boundary, acceptor_boundary = left_boundary, right_boundary
        else:
            donor_boundary, acceptor_boundary = right_boundary, left_boundary
        links[intron["Chr"]][donor_boundary].append((idx, "donor"))
        links[intron["Chr"]][acceptor_boundary].append((idx, "acceptor"))
    coordinates = {chrom: sorted(values) for chrom, values in links.items()}
    return links, coordinates


def write_merged_boundary_bed(path, coordinates, anchor):
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        for chrom in sorted(coordinates):
            intervals = []
            for boundary in coordinates[chrom]:
                # Requested 1-based region: boundary-anchor .. boundary+anchor-1.
                start0 = max(0, boundary - anchor - 1)
                end0 = boundary + anchor - 1
                intervals.append((start0, end0))
            if not intervals:
                continue
            merged = [list(intervals[0])]
            for start, end in intervals[1:]:
                if start <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], end)
                else:
                    merged.append([start, end])
            for start, end in merged:
                handle.write(f"{chrom}\t{start}\t{end}\n")


def matched_blocks(pos, cigar):
    ref = pos
    for length_text, op in CIGAR_RE.findall(cigar):
        length = int(length_text)
        if op in {"M", "=", "X"}:
            yield ref, ref + length - 1
            ref += length
        elif op in {"D", "N"}:
            ref += length
        elif op in {"I", "S", "H", "P"}:
            continue


def count_unspliced(bam, bed, introns, links, coordinates, samtools, threads, anchor):
    donor = [0] * len(introns)
    acceptor = [0] * len(introns)
    command = [
        samtools, "view", "-@", str(threads), "-q", "255", "-F", str(FATAL_FLAGS),
        "-L", str(bed), str(bam),
    ]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    alignments = 0
    assert process.stdout is not None
    for line in process.stdout:
        fields = line.rstrip("\n\r").split("\t")
        if len(fields) < 6 or fields[2] == "*" or fields[5] == "*":
            continue
        chrom = fields[2]
        positions = coordinates.get(chrom)
        if not positions:
            continue
        try:
            pos = int(fields[3])
        except ValueError:
            continue
        alignments += 1
        for block_start, block_end in matched_blocks(pos, fields[5]):
            low = block_start + anchor
            high = block_end - anchor + 1
            if low > high:
                continue
            left = bisect.bisect_left(positions, low)
            right = bisect.bisect_right(positions, high)
            for boundary in positions[left:right]:
                for idx, side in links[chrom][boundary]:
                    if side == "donor":
                        donor[idx] += 1
                    else:
                        acceptor[idx] += 1
    stderr = process.stderr.read() if process.stderr is not None else ""
    return_code = process.wait()
    if return_code != 0:
        raise RuntimeError(
            f"samtools view failed ({return_code}) for {bam}: {stderr[-2000:]}"
        )
    return donor, acceptor, alignments


OUTPUT_FIELDS = [
    "Group", "Species_code", "Reference_code", "Stage", "Library",
    "Mapping_status", "Analysis_tier", "Intron_ID", "Protein_ID", "Transcript_ID",
    "Chr", "Strand", "Intron_order", "Total_introns", "Intron_start", "Intron_end",
    "Intron_length", "Peak_class", "SJ_detected", "SJ_annotated", "SJ_motif_code",
    "Junction_unique_reads", "Junction_multi_reads", "Junction_max_overhang",
    "Donor_unspliced_unique_alignments", "Acceptor_unspliced_unique_alignments",
    "Unspliced_mean", "Total_unique_evidence", "Splicing_efficiency",
    "Intron_retention_fraction", "Callable_ge5", "Callable_ge10", "Callable_ge20",
]


def process_library(row, mapping_qc, introns, outdir, args):
    library = row["Library"]
    key = (row["Species_code"], row["Stage"], library)
    qc = mapping_qc.get(key)
    if qc is None:
        raise RuntimeError(f"No mapping QC row for {key}")
    bam = Path(row["Sorted_BAM"]).expanduser()
    sj_path = Path(row["STAR_junctions"]).expanduser()
    bai = Path(row["BAM_index"]).expanduser()
    for path in (bam, bai, sj_path):
        if not path.is_file():
            raise FileNotFoundError(path)

    stem = safe_name("{}_{}_{}".format(row["Species_code"], row["Stage"], library))
    per_dir = outdir / "per_library"
    per_dir.mkdir(parents=True, exist_ok=True)
    output_path = per_dir / f"{stem}.splicing_evidence.tsv"
    qc_json = per_dir / f"{stem}.qc.json"
    bed_path = per_dir / f"{stem}.boundaries.bed"
    if args.resume and output_path.is_file() and qc_json.is_file():
        saved = json.loads(qc_json.read_text(encoding="utf-8"))
        if (
            saved.get("BAM") == str(bam) and saved.get("Anchor") == args.anchor
            and saved.get("Annotated_introns") == len(introns)
        ):
            print(f"[{library}] checkpoint found; skipping", flush=True)
            return saved, output_path

    links, coordinates = build_boundary_index(introns)
    write_merged_boundary_bed(bed_path, coordinates, args.anchor)
    print(f"[{library}] loading STAR junctions", flush=True)
    sj = load_sj(sj_path)
    print(f"[{library}] scanning unique BAM alignments near intron boundaries", flush=True)
    donor, acceptor, scanned = count_unspliced(
        bam, bed_path, introns, links, coordinates,
        args.samtools, args.samtools_threads, args.anchor,
    )

    status = qc["Status"]
    tier = "MAIN" if status == "PASS" else "SENSITIVITY_ONLY"
    counts = Counter()
    class_counts = defaultdict(Counter)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for idx, intron in enumerate(introns):
            sj_value = choose_sj(
                sj.get((intron["Chr"], intron["Intron_start"], intron["Intron_end"]), []),
                intron["Strand"],
            )
            j = sj_value["unique"]
            u = (donor[idx] + acceptor[idx]) / 2.0
            total = j + u
            efficiency = j / total if total > 0 else None
            retention = u / total if total > 0 else None
            cls = intron["Peak_class"]
            counts["Annotated_introns"] += 1
            counts["SJ_detected"] += j > 0
            counts["Unspliced_detected"] += u > 0
            for threshold in (5, 10, 20):
                counts[f"Callable_ge{threshold}"] += total >= threshold
                class_counts[cls][f"Callable_ge{threshold}"] += total >= threshold
            class_counts[cls]["Annotated_introns"] += 1
            class_counts[cls]["SJ_detected"] += j > 0
            record = {
                "Group": row["Group"], "Species_code": row["Species_code"],
                "Reference_code": row["Reference_code"], "Stage": row["Stage"],
                "Library": library, "Mapping_status": status, "Analysis_tier": tier,
                **{key: intron[key] for key in [
                    "Intron_ID", "Protein_ID", "Transcript_ID", "Chr", "Strand",
                    "Intron_order", "Total_introns", "Intron_start", "Intron_end",
                    "Intron_length", "Peak_class",
                ]},
                "SJ_detected": "YES" if j > 0 else "NO",
                "SJ_annotated": sj_value["annotated"],
                "SJ_motif_code": sj_value["motif"],
                "Junction_unique_reads": j,
                "Junction_multi_reads": sj_value["multi"],
                "Junction_max_overhang": sj_value["overhang"],
                "Donor_unspliced_unique_alignments": donor[idx],
                "Acceptor_unspliced_unique_alignments": acceptor[idx],
                "Unspliced_mean": f"{u:.6f}",
                "Total_unique_evidence": f"{total:.6f}",
                "Splicing_efficiency": "NA" if efficiency is None else f"{efficiency:.8f}",
                "Intron_retention_fraction": "NA" if retention is None else f"{retention:.8f}",
                "Callable_ge5": "YES" if total >= 5 else "NO",
                "Callable_ge10": "YES" if total >= 10 else "NO",
                "Callable_ge20": "YES" if total >= 20 else "NO",
            }
            writer.writerow(record)

    saved = {
        "Group": row["Group"], "Species_code": row["Species_code"],
        "Reference_code": row["Reference_code"], "Stage": row["Stage"],
        "Library": library, "Mapping_status": status, "Analysis_tier": tier,
        "BAM": str(bam), "Anchor": args.anchor,
        "Annotated_introns": counts["Annotated_introns"],
        "SJ_detected": counts["SJ_detected"],
        "Unspliced_detected": counts["Unspliced_detected"],
        "Callable_ge5": counts["Callable_ge5"],
        "Callable_ge10": counts["Callable_ge10"],
        "Callable_ge20": counts["Callable_ge20"],
        "Boundary_nearby_alignments_scanned": scanned,
        "Class_counts": {key: dict(value) for key, value in class_counts.items()},
    }
    qc_json.write_text(json.dumps(saved, indent=2, sort_keys=True), encoding="utf-8")
    print(
        f"[{library}] completed: introns={len(introns):,}, "
        f"callable>=10={counts['Callable_ge10']:,}", flush=True,
    )
    return saved, output_path


def combine_outputs(paths, target):
    with Path(target).open("w", encoding="utf-8", newline="") as output:
        wrote_header = False
        for path in paths:
            with Path(path).open(encoding="utf-8") as source:
                header = source.readline()
                if not wrote_header:
                    output.write(header)
                    wrote_header = True
                shutil.copyfileobj(source, output, length=16 * 1024 * 1024)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--intron-table", required=True)
    ap.add_argument("--mapping-manifest", required=True)
    ap.add_argument("--mapping-qc", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--samtools-threads", type=int, default=8)
    ap.add_argument("--anchor", type=int, default=8)
    ap.add_argument("--peak34-low", type=int, default=30)
    ap.add_argument("--peak34-high", type=int, default=39)
    ap.add_argument("--peak73-low", type=int, default=68)
    ap.add_argument("--peak73-high", type=int, default=78)
    ap.add_argument(
        "--expected-libraries", type=int, default=None,
        help="Optional exact mapping-library count required for this run.",
    )
    ap.add_argument(
        "--output-prefix", default="All_species_peak_intron_splicing_evidence",
        help="Prefix for combined evidence and QC tables.",
    )
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    if args.anchor < 1:
        raise RuntimeError("--anchor must be positive")
    if args.expected_libraries is not None and args.expected_libraries < 1:
        raise RuntimeError("--expected-libraries must be positive")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.output_prefix):
        raise RuntimeError("--output-prefix contains unsafe characters")
    if shutil.which(args.samtools) is None:
        raise RuntimeError(f"samtools not found: {args.samtools}")
    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    manifest = read_tsv(args.mapping_manifest)
    if args.expected_libraries is not None and len(manifest) != args.expected_libraries:
        raise RuntimeError(
            f"Expected {args.expected_libraries} mapping libraries, observed {len(manifest)}"
        )
    if not manifest:
        raise RuntimeError("Mapping manifest contains no libraries")
    prefix = args.output_prefix
    wanted = {row["Reference_code"] for row in manifest}
    introns_by_species, conflicts = load_introns(args.intron_table, wanted, args)
    if set(introns_by_species) != wanted:
        raise RuntimeError(
            f"Reference/intron mismatch: manifest={sorted(wanted)}, introns={sorted(introns_by_species)}"
        )
    mapping_qc = load_mapping_qc(args.mapping_qc)

    with (outdir / f"{prefix}_conflicts.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Line", "Reference_code", "Protein_ID", "Reason"])
        writer.writerows(conflicts)
    if conflicts:
        raise RuntimeError(f"Intron-table conflicts detected: {len(conflicts)}")

    library_summaries = []
    per_paths = []
    for number, row in enumerate(manifest, 1):
        reference = row["Reference_code"]
        print(f"[{number}/{len(manifest)}] {row['Library']} ({reference})", flush=True)
        summary, path = process_library(
            row, mapping_qc, introns_by_species[reference], outdir, args
        )
        library_summaries.append(summary)
        per_paths.append(path)

    combined = outdir / f"{prefix}.tsv"
    combine_outputs(per_paths, combined)

    summary_fields = [
        "Group", "Species_code", "Reference_code", "Stage", "Library",
        "Mapping_status", "Analysis_tier", "Annotated_introns", "SJ_detected",
        "Unspliced_detected", "Callable_ge5", "Callable_ge10", "Callable_ge20",
        "Boundary_nearby_alignments_scanned",
    ]
    with (outdir / f"{prefix}_library_qc.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for summary in library_summaries:
            writer.writerow({key: summary[key] for key in summary_fields})

    with (outdir / f"{prefix}_class_qc.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        fields = [
            "Species_code", "Stage", "Library", "Mapping_status", "Analysis_tier",
            "Peak_class", "Annotated_introns", "SJ_detected", "Callable_ge5",
            "Callable_ge10", "Callable_ge20",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for summary in library_summaries:
            for cls in ("P34", "P73", "OTHER"):
                values = Counter(summary["Class_counts"].get(cls, {}))
                writer.writerow({
                    "Species_code": summary["Species_code"], "Stage": summary["Stage"],
                    "Library": summary["Library"], "Mapping_status": summary["Mapping_status"],
                    "Analysis_tier": summary["Analysis_tier"], "Peak_class": cls,
                    "Annotated_introns": values["Annotated_introns"],
                    "SJ_detected": values["SJ_detected"],
                    "Callable_ge5": values["Callable_ge5"],
                    "Callable_ge10": values["Callable_ge10"],
                    "Callable_ge20": values["Callable_ge20"],
                })

    with (outdir / f"{prefix}_parameters.tsv").open(
        "w", encoding="utf-8"
    ) as handle:
        handle.write("Parameter\tValue\n")
        handle.write(f"Intron_table\t{Path(args.intron_table).expanduser().resolve()}\n")
        handle.write(f"Mapping_manifest\t{Path(args.mapping_manifest).expanduser().resolve()}\n")
        handle.write(f"Mapping_qc\t{Path(args.mapping_qc).expanduser().resolve()}\n")
        handle.write(f"Libraries\t{len(manifest)}\n")
        handle.write(f"Peak34_window\t{args.peak34_low}-{args.peak34_high}\n")
        handle.write(f"Peak73_window\t{args.peak73_low}-{args.peak73_high}\n")
        handle.write(f"Unspliced_boundary_anchor_bp\t{args.anchor}\n")
        handle.write("Spliced_evidence\tSTAR exact-coordinate unique junction reads\n")
        handle.write("Unspliced_evidence\tmean of donor- and acceptor-crossing unique alignments\n")
        handle.write("Splicing_efficiency\tJ/(J+U)\n")
        handle.write("Intron_retention_fraction\tU/(J+U)\n")
        handle.write("Coverage_thresholds\t5;10;20\n")
        handle.write("Main_sample_rule\tmapping Status=PASS\n")
        handle.write("Sensitivity_sample_rule\tmapping Status=WARN or FAIL\n")

    main_count = sum(x["Analysis_tier"] == "MAIN" for x in library_summaries)
    sensitivity_count = len(library_summaries) - main_count
    with (outdir / f"{prefix}_run_qc.tsv").open(
        "w", encoding="utf-8"
    ) as handle:
        handle.write("Metric\tValue\n")
        handle.write(f"Libraries\t{len(library_summaries)}\n")
        handle.write(f"Main_libraries\t{main_count}\n")
        handle.write(f"Sensitivity_only_libraries\t{sensitivity_count}\n")
        handle.write(f"Reference_species\t{len(wanted)}\n")
        handle.write(f"Intron_conflicts\t{len(conflicts)}\n")
        handle.write("Run_status\tPASS\n")
    print(f"PASS: combined evidence table: {combined}", flush=True)


if __name__ == "__main__":
    main()
