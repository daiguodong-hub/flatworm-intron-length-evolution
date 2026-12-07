#!/usr/bin/env python3
"""Build the 50-species intron-detail input after adding seven species.

The 43-species table is preserved row-for-row except that Smed is relabelled
from the broad historical label Rhabditophora to Tricladida.  For each new
species, introns are inferred from exon intervals.  CDS intervals are used
only for transcripts without usable exon annotation, which is recorded in QC.
Only transcript IDs present in the final-clean protein FASTA are considered.
"""

import argparse
import csv
import gzip
import shutil
from collections import Counter, defaultdict
from pathlib import Path


EXPECTED_NEW = {"Gkob", "Mcli", "Mhyx", "Ofus", "Pcro", "Snov", "Spol"}
NEW_GROUP = {
    "Gkob": "Monogenea",
    "Mcli": "Macrostomorpha",
    "Mhyx": "Macrostomorpha",
    "Ofus": "Annelida",
    "Pcro": "Polycladida",
    "Snov": "Tricladida",
    "Spol": "Tricladida",
}
EXPECTED_HEADER = [
    "Species", "Group", "Protein_ID", "Transcript_ID", "Chr", "Strand",
    "Feature_used", "Intron_order", "Total_introns", "Intron_start",
    "Intron_end", "Intron_length", "Peak68_78",
]


def open_text(path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def parse_attrs(text):
    result = defaultdict(list)
    for raw in text.strip().strip(";").split(";"):
        part = raw.strip()
        if not part:
            continue
        if "=" in part:
            key, value = part.split("=", 1)
            values = value.split(",")
        elif " " in part:
            key, value = part.split(None, 1)
            values = [value.strip().strip('"')]
        else:
            continue
        result[key].extend(x.strip().strip('"') for x in values if x.strip())
    return result


def fasta_ids(path):
    ids = set()
    duplicate = set()
    with open_text(path) as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            seq_id = line[1:].strip().split()[0]
            if seq_id in ids:
                duplicate.add(seq_id)
            ids.add(seq_id)
    return ids, duplicate


def feature_parents(feature, attrs):
    values = list(attrs.get("Parent", []))
    if not values:
        values += attrs.get("transcript_id", [])
    if feature in {"mrna", "transcript"} and not values:
        values += attrs.get("ID", [])
    return values


def resolve_manifest_path(value, manifest_dir):
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = manifest_dir / path
    return path.resolve()


def read_manifest(path):
    path = Path(path).expanduser().resolve()
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"Species_code", "GFF3", "Protein"}
    missing_columns = required - set(rows[0] if rows else [])
    if missing_columns:
        raise RuntimeError("Manifest is missing columns: " + ", ".join(sorted(missing_columns)))
    codes = [row["Species_code"].strip() for row in rows]
    if set(codes) != EXPECTED_NEW or len(codes) != len(EXPECTED_NEW):
        raise RuntimeError(
            "New-species manifest mismatch: expected={} observed={}".format(
                ",".join(sorted(EXPECTED_NEW)), ",".join(codes)
            )
        )
    for row in rows:
        row["GFF3"] = str(resolve_manifest_path(row["GFF3"], path.parent))
        row["Protein"] = str(resolve_manifest_path(row["Protein"], path.parent))
    return rows


def collect_gff_intervals(gff_path, allowed_ids):
    intervals = {"exon": defaultdict(list), "CDS": defaultdict(list)}
    transcript_records = set()
    malformed = 0
    with open_text(gff_path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\n\r").split("\t")
            if len(cols) < 9:
                malformed += 1
                continue
            feature_lower = cols[2].lower()
            attrs = parse_attrs(cols[8])
            if feature_lower in {"mrna", "transcript"}:
                transcript_records.update(x for x in attrs.get("ID", []) if x in allowed_ids)
                continue
            if feature_lower not in {"exon", "cds"}:
                continue
            try:
                start, end = int(cols[3]), int(cols[4])
            except ValueError:
                malformed += 1
                continue
            if start > end or cols[6] not in {"+", "-"}:
                malformed += 1
                continue
            target = "exon" if feature_lower == "exon" else "CDS"
            for tid in feature_parents(feature_lower, attrs):
                if tid in allowed_ids:
                    intervals[target][tid].append((cols[0], cols[6], start, end, line_number))
    return intervals, transcript_records, malformed


def transcript_introns(records):
    """Return transcript-direction introns or an explicit conflict reason."""
    loci = {(x[0], x[1]) for x in records}
    if len(loci) != 1:
        return None, "MULTIPLE_SEQID_OR_STRAND"
    chrom, strand = next(iter(loci))
    blocks = sorted({(x[2], x[3]) for x in records})
    if len(blocks) < 2:
        return [], None
    for left, right in zip(blocks, blocks[1:]):
        if right[0] <= left[1]:
            return None, "OVERLAPPING_FEATURE_BLOCKS"
    genomic_introns = [(left[1] + 1, right[0] - 1) for left, right in zip(blocks, blocks[1:])]
    ordered = genomic_introns if strand == "+" else list(reversed(genomic_introns))
    return [(chrom, strand, start, end) for start, end in ordered], None


def extract_species(row, writer, conflict_writer):
    species = row["Species_code"].strip()
    group = NEW_GROUP[species]
    proteins, duplicate_ids = fasta_ids(row["Protein"])
    if duplicate_ids:
        raise RuntimeError(f"{species}: duplicate protein FASTA IDs ({len(duplicate_ids)})")
    intervals, tx_records, malformed = collect_gff_intervals(row["GFF3"], proteins)
    stats = Counter()
    stats["Protein_FASTA_IDs"] = len(proteins)
    stats["Explicit_transcripts_matched"] = len(tx_records)
    stats["Malformed_GFF_rows"] = malformed

    for tid in sorted(proteins):
        exon_records = intervals["exon"].get(tid, [])
        cds_records = intervals["CDS"].get(tid, [])
        selected_name = None
        selected_records = None

        # Exon annotation is primary. A single exon cannot define an intron;
        # if multiple CDS blocks exist, they provide coding-intron evidence.
        if len({(x[0], x[1], x[2], x[3]) for x in exon_records}) >= 2:
            selected_name, selected_records = "exon", exon_records
        elif len({(x[0], x[1], x[2], x[3]) for x in cds_records}) >= 2:
            selected_name, selected_records = "CDS", cds_records
        else:
            stats["Zero_intron_or_no_usable_blocks"] += 1
            continue

        introns, reason = transcript_introns(selected_records)
        if reason:
            stats["Conflicting_transcripts"] += 1
            conflict_writer.writerow([species, tid, reason, selected_name])
            continue
        if not introns:
            stats["Zero_intron_or_no_usable_blocks"] += 1
            continue

        stats[f"Transcripts_using_{selected_name}"] += 1
        stats[f"Introns_from_{selected_name}"] += len(introns)
        total = len(introns)
        for order, (chrom, strand, start, end) in enumerate(introns, 1):
            length = end - start + 1
            if length <= 0:
                stats["Invalid_introns"] += 1
                conflict_writer.writerow([species, tid, "NONPOSITIVE_INTRON_LENGTH", selected_name])
                continue
            writer.writerow([
                species, group, tid, tid, chrom, strand, selected_name,
                order, total, start, end, length,
                "YES" if 68 <= length <= 78 else "NO",
            ])
            stats["Output_introns"] += 1
    return stats


def copy_old_and_collect(old_path, combined_handle):
    old_species = {}
    rows = 0
    with Path(old_path).expanduser().resolve().open(encoding="utf-8-sig", newline="") as src:
        reader = csv.reader(src, delimiter="\t")
        header = next(reader)
        if header != EXPECTED_HEADER:
            raise RuntimeError("Unexpected old intron-table header: " + repr(header))
        writer = csv.writer(combined_handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in reader:
            if not row or row[0] == "Species":
                continue
            if len(row) != len(EXPECTED_HEADER):
                raise RuntimeError(f"Malformed old intron row at data row {rows + 1}")
            if row[0] == "Smed" and row[1] == "Rhabditophora":
                row[1] = "Tricladida"
            previous = old_species.setdefault(row[0], row[1])
            if previous != row[1]:
                raise RuntimeError(f"Old species {row[0]} has multiple Group values")
            writer.writerow(row)
            rows += 1
    return old_species, rows


def link_gffs(rows, directory):
    directory.mkdir(parents=True, exist_ok=True)
    for row in rows:
        target = directory / (row["Species_code"] + ".gff3")
        source = Path(row["GFF3"]).resolve()
        if target.exists() or target.is_symlink():
            target.unlink()
        try:
            target.symlink_to(source)
        except OSError:
            shutil.copy2(source, target)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--old-intron", required=True, help="43-species All_species_intron_detail_updated2.tsv")
    ap.add_argument("--new-manifest", required=True, help="new_species_final_clean_manifest.tsv")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    rows = read_manifest(args.new_manifest)

    new_path = outdir / "New7_species_intron_detail.tsv"
    conflict_path = outdir / "New7_species_intron_detail_conflicts.tsv"
    combined_path = outdir / "All_50_species_intron_detail.tsv"
    qc_path = outdir / "New7_species_intron_detail_species_qc.tsv"
    run_qc_path = outdir / "prepare_50_species_intron_detail_run_qc.tsv"
    group_path = outdir / "species_group_50.tsv"

    with new_path.open("w", encoding="utf-8", newline="") as new_handle, \
            conflict_path.open("w", encoding="utf-8", newline="") as conflict_handle:
        writer = csv.writer(new_handle, delimiter="\t", lineterminator="\n")
        conflict_writer = csv.writer(conflict_handle, delimiter="\t", lineterminator="\n")
        writer.writerow(EXPECTED_HEADER)
        conflict_writer.writerow(["Species", "Transcript_ID", "Reason", "Feature_attempted"])
        species_stats = []
        for row in rows:
            print(f"[{row['Species_code']}] extracting introns", flush=True)
            stats = extract_species(row, writer, conflict_writer)
            species_stats.append((row["Species_code"], stats))

    with combined_path.open("w", encoding="utf-8", newline="") as combined:
        old_species, old_rows = copy_old_and_collect(args.old_intron, combined)
        with new_path.open(encoding="utf-8") as new_handle:
            next(new_handle)
            shutil.copyfileobj(new_handle, combined, length=16 * 1024 * 1024)

    overlap = set(old_species) & EXPECTED_NEW
    all_species = dict(old_species)
    all_species.update(NEW_GROUP)
    if len(old_species) != 43 or overlap or len(all_species) != 50:
        raise RuntimeError(
            f"Species-set failure: old={len(old_species)}, overlap={sorted(overlap)}, combined={len(all_species)}"
        )

    qc_fields = [
        "Species", "Group", "Protein_FASTA_IDs", "Explicit_transcripts_matched",
        "Transcripts_using_exon", "Introns_from_exon", "Transcripts_using_CDS",
        "Introns_from_CDS", "Zero_intron_or_no_usable_blocks",
        "Conflicting_transcripts", "Malformed_GFF_rows", "Invalid_introns",
        "Output_introns", "Status",
    ]
    with qc_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=qc_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for species, stats in species_stats:
            record = {key: stats[key] for key in qc_fields if key not in {"Species", "Group", "Status"}}
            record.update({
                "Species": species,
                "Group": NEW_GROUP[species],
                "Status": "PASS" if stats["Output_introns"] > 0 and stats["Invalid_introns"] == 0 else "FAIL",
            })
            writer.writerow(record)

    with group_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Species", "Group"])
        for species, group in all_species.items():
            writer.writerow([species, group])

    link_gffs(rows, outdir / "new7_gff")
    total_new_introns = sum(stats["Output_introns"] for _, stats in species_stats)
    pass_species = sum(stats["Output_introns"] > 0 and stats["Invalid_introns"] == 0 for _, stats in species_stats)
    with run_qc_path.open("w", encoding="utf-8") as handle:
        handle.write("Metric\tValue\n")
        handle.write(f"Old_species\t{len(old_species)}\n")
        handle.write(f"New_species\t{len(species_stats)}\n")
        handle.write(f"Combined_species\t{len(all_species)}\n")
        handle.write(f"Old_intron_rows\t{old_rows}\n")
        handle.write(f"New_intron_rows\t{total_new_introns}\n")
        handle.write(f"New_species_PASS\t{pass_species}\n")
        handle.write(f"Run_status\t{'PASS' if pass_species == 7 else 'FAIL'}\n")

    if pass_species != 7:
        raise RuntimeError(f"New-species intron QC failed: PASS={pass_species}/7")
    print(
        f"PASS: old species={len(old_species)}, new species=7, total=50; "
        f"old introns={old_rows:,}, new introns={total_new_introns:,}",
        flush=True,
    )
    print(f"Combined table: {combined_path}", flush=True)


if __name__ == "__main__":
    main()
