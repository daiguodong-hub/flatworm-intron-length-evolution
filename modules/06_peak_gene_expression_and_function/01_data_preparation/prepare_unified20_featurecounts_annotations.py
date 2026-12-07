#!/usr/bin/env python3
"""Create gene-level SAF annotations for the nine unified20 references.

GFF3/GTF hierarchies are resolved as gene -> transcript -> exon.  When a
reference has no usable exon rows, CDS is used as a documented fallback.
Intervals are merged within each gene so alternative isoforms do not duplicate
the gene length used for expression normalization.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path


GFF_NAMES = {
    "EgG1": "EgG1_genome.gff",
    "Emul": "Emul_genome1.gff",
    "Hmic": "Hmic_genomic.gff",
    "Thyd": "Thyd_genomic1.gff",
    "Sjap": "Sjap_genomic.gff",
    "Sbov": "Sbov_genomic.gff",
    "Shae": "Shae_genomic.gff",
    "Sman": "Sman_genomic.gff",
    "Tpi": "Tpi_genome1.gff",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--mapping-manifest", required=True, type=Path)
    p.add_argument("--gff-dir", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--prefix", default="All_50_species_RNAseq_unified20_featurecounts_annotation")
    p.add_argument("--expected-references", type=int, default=9)
    p.add_argument("--minimum-genes", type=int, default=500)
    return p.parse_args()


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise RuntimeError(f"No data rows: {path}")
    return rows


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def parse_attributes(text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for item in text.strip().strip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
        else:
            match = re.match(r"(\S+)\s+[\"']?(.*?)[\"']?$", item)
            if not match:
                continue
            key, value = match.groups()
        result[key.strip()] = value.strip().strip('"').strip("'")
    return result


def first(attrs: dict[str, str], *keys: str) -> str:
    for key in keys:
        value = attrs.get(key, "").strip()
        if value:
            return value
    return ""


def read_records(path: Path) -> tuple[list[tuple], Counter, int]:
    records: list[tuple] = []
    counts: Counter = Counter()
    malformed = 0
    with open_text(path) as handle:
        for line_no, raw in enumerate(handle, 1):
            stripped = raw.strip()
            if stripped == "##FASTA":
                break
            if not stripped or stripped.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            while len(fields) > 9 and not fields[-1].strip():
                fields.pop()
            if len(fields) != 9:
                malformed += 1
                continue
            chrom, _, feature, start_s, end_s, _, strand, _, attr_text = fields
            try:
                start, end = int(start_s), int(end_s)
            except ValueError:
                malformed += 1
                continue
            if start < 1 or end < start or strand not in {"+", "-", ".", "?"}:
                malformed += 1
                continue
            attrs = parse_attributes(attr_text)
            records.append((chrom, feature, start, end, strand, attrs, line_no))
            counts[feature.lower()] += 1
    return records, counts, malformed


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    result: list[list[int]] = []
    for start, end in sorted(set(intervals)):
        if not result or start > result[-1][1] + 1:
            result.append([start, end])
        else:
            result[-1][1] = max(result[-1][1], end)
    return [(x, y) for x, y in result]


def build_reference(reference: str, gff: Path, saf: Path) -> tuple[dict, list[dict], list[dict], list[dict]]:
    records, counts, malformed = read_records(gff)
    transcript_to_gene: dict[str, str] = {}
    gene_ids: set[str] = set()
    transcript_rows: list[dict] = []
    conflicts: list[dict] = []

    for _, feature, _, _, _, attrs, line_no in records:
        f = feature.lower()
        if f == "gene":
            gid = first(attrs, "ID", "gene_id", "gene", "Name")
            if gid:
                gene_ids.add(gid)
        elif f in {"mrna", "transcript"}:
            tid = first(attrs, "ID", "transcript_id")
            parent = first(attrs, "Parent", "gene_id", "gene")
            if "," in parent:
                parent = parent.split(",", 1)[0]
            gid = parent or tid
            if tid and gid:
                previous = transcript_to_gene.get(tid)
                if previous and previous != gid:
                    conflicts.append({"Reference_code": reference, "Item": tid, "Reason": "transcript_maps_to_multiple_genes", "Detail": f"{previous};{gid};line={line_no}"})
                transcript_to_gene[tid] = gid
                gene_ids.add(gid)

    exon_available = counts["exon"] > 0
    source_feature = "exon" if exon_available else "CDS"
    features: dict[tuple[str, str, str], list[tuple[int, int]]] = defaultdict(list)
    orphan_parents = 0
    mapped_rows = 0
    for chrom, feature, start, end, strand, attrs, line_no in records:
        if feature.lower() != source_feature.lower():
            continue
        direct_gene = first(attrs, "gene_id", "gene")
        parents = first(attrs, "Parent", "transcript_id")
        parent_list = [x.strip() for x in parents.split(",") if x.strip()]
        genes: set[str] = set()
        if direct_gene:
            genes.add(direct_gene)
        for parent in parent_list:
            genes.add(transcript_to_gene.get(parent, parent))
            if parent not in transcript_to_gene and parent not in gene_ids:
                # MAKER-style annotations may use the mRNA ID directly as the
                # gene-level identifier. It is retained but documented.
                orphan_parents += 1
        if not genes:
            conflicts.append({"Reference_code": reference, "Item": f"line:{line_no}", "Reason": "feature_without_gene_or_parent", "Detail": source_feature})
            continue
        normalized_strand = strand if strand in {"+", "-"} else "."
        for gid in genes:
            features[(gid, chrom, normalized_strand)].append((start, end))
            gene_ids.add(gid)
        mapped_rows += 1

    saf_rows: list[dict] = []
    length_by_gene = Counter()
    segments_by_gene = Counter()
    chroms_by_gene: dict[str, set[str]] = defaultdict(set)
    strands_by_gene: dict[str, set[str]] = defaultdict(set)
    for (gid, chrom, strand), intervals in sorted(features.items()):
        for start, end in merge_intervals(intervals):
            saf_rows.append({"GeneID": gid, "Chr": chrom, "Start": start, "End": end, "Strand": strand})
            length_by_gene[gid] += end - start + 1
            segments_by_gene[gid] += 1
            chroms_by_gene[gid].add(chrom)
            strands_by_gene[gid].add(strand)

    with saf.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["GeneID", "Chr", "Start", "End", "Strand"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(saf_rows)

    length_rows: list[dict] = []
    for gid in sorted(length_by_gene):
        length_rows.append({
            "Reference_code": reference, "Gene_ID": gid,
            "Union_feature_length_bp": length_by_gene[gid],
            "Merged_segments": segments_by_gene[gid],
            "Chromosomes": ";".join(sorted(chroms_by_gene[gid])),
            "Strands": ";".join(sorted(strands_by_gene[gid])),
            "Feature_source": source_feature,
        })
        if len(chroms_by_gene[gid]) > 1 or len({x for x in strands_by_gene[gid] if x != "."}) > 1:
            conflicts.append({"Reference_code": reference, "Item": gid, "Reason": "gene_spans_multiple_chromosomes_or_strands", "Detail": f"chroms={len(chroms_by_gene[gid])};strands={';'.join(sorted(strands_by_gene[gid]))}"})

    for tid, gid in sorted(transcript_to_gene.items()):
        transcript_rows.append({"Reference_code": reference, "Transcript_ID": tid, "Gene_ID": gid})

    qc = {
        "Reference_code": reference, "Annotation_gff": str(gff),
        "Feature_source": source_feature, "Raw_gene_rows": counts["gene"],
        "Raw_transcript_rows": counts["mrna"] + counts["transcript"],
        "Raw_exon_rows": counts["exon"], "Raw_CDS_rows": counts["cds"],
        "Mapped_source_feature_rows": mapped_rows,
        "Transcripts_mapped_to_genes": len(transcript_to_gene),
        "Genes_in_SAF": len(length_by_gene), "SAF_segments": len(saf_rows),
        "Total_union_feature_bp": sum(length_by_gene.values()),
        "Orphan_parent_assignments_retained": orphan_parents,
        "Malformed_or_invalid_rows": malformed,
        "Conflict_rows": len(conflicts), "SAF_path": str(saf),
    }
    return qc, transcript_rows, length_rows, conflicts


def main() -> None:
    a = parse_args()
    mapping = read_tsv(a.mapping_manifest.resolve())
    refs = sorted({r["Reference_code"].strip() for r in mapping if r.get("Reference_code", "").strip()})
    a.outdir.mkdir(parents=True, exist_ok=True)
    saf_dir = a.outdir / "saf"
    saf_dir.mkdir(exist_ok=True)
    prefix = a.outdir / a.prefix

    all_qc: list[dict] = []
    all_tx: list[dict] = []
    all_lengths: list[dict] = []
    all_conflicts: list[dict] = []
    fatal: list[str] = []
    if len(refs) != a.expected_references:
        fatal.append(f"expected_{a.expected_references}_references_found_{len(refs)}")

    for ref in refs:
        name = GFF_NAMES.get(ref)
        if not name:
            fatal.append(f"no_GFF_mapping_for_{ref}")
            continue
        gff = (a.gff_dir / name).resolve()
        if not gff.is_file() or gff.stat().st_size == 0:
            fatal.append(f"missing_or_empty_GFF:{ref}:{gff}")
            continue
        saf = (saf_dir / f"{ref}.gene_union.saf").resolve()
        qc, tx, lengths, conflicts = build_reference(ref, gff, saf)
        status_reasons = []
        if qc["Genes_in_SAF"] < a.minimum_genes:
            status_reasons.append("too_few_genes")
        if qc["Mapped_source_feature_rows"] == 0:
            status_reasons.append("no_mapped_features")
        if qc["Malformed_or_invalid_rows"]:
            status_reasons.append("malformed_or_invalid_GFF_rows")
        if any(x["Reason"] in {"transcript_maps_to_multiple_genes", "feature_without_gene_or_parent", "gene_spans_multiple_chromosomes_or_strands"} for x in conflicts):
            status_reasons.append("fatal_annotation_conflict")
        qc["Status"] = "PASS" if not status_reasons else "FAIL"
        qc["Reason"] = ";".join(status_reasons) if status_reasons else "OK"
        if status_reasons:
            fatal.append(f"{ref}:{qc['Reason']}")
        all_qc.append(qc)
        all_tx.extend(tx)
        all_lengths.extend(lengths)
        all_conflicts.extend(conflicts)
        print(f"{ref}\t{qc['Status']}\tgenes={qc['Genes_in_SAF']}\tfeature={qc['Feature_source']}")

    write_tsv(Path(f"{prefix}_reference_qc.tsv"), all_qc, [
        "Reference_code", "Annotation_gff", "Feature_source", "Raw_gene_rows",
        "Raw_transcript_rows", "Raw_exon_rows", "Raw_CDS_rows",
        "Mapped_source_feature_rows", "Transcripts_mapped_to_genes", "Genes_in_SAF",
        "SAF_segments", "Total_union_feature_bp", "Orphan_parent_assignments_retained",
        "Malformed_or_invalid_rows", "Conflict_rows", "SAF_path", "Status", "Reason",
    ])
    write_tsv(Path(f"{prefix}_transcript_gene_map.tsv"), all_tx, ["Reference_code", "Transcript_ID", "Gene_ID"])
    write_tsv(Path(f"{prefix}_gene_lengths.tsv"), all_lengths, [
        "Reference_code", "Gene_ID", "Union_feature_length_bp", "Merged_segments",
        "Chromosomes", "Strands", "Feature_source",
    ])
    write_tsv(Path(f"{prefix}_conflicts.tsv"), all_conflicts, ["Reference_code", "Item", "Reason", "Detail"])
    run_qc = [
        {"Metric": "Run_status", "Value": "PASS" if not fatal and len(all_qc) == a.expected_references else "REVIEW_REQUIRED"},
        {"Metric": "References_expected", "Value": a.expected_references},
        {"Metric": "References_observed", "Value": len(refs)},
        {"Metric": "References_PASS", "Value": sum(x["Status"] == "PASS" for x in all_qc)},
        {"Metric": "Genes_in_SAF_total", "Value": len(all_lengths)},
        {"Metric": "Transcript_gene_links", "Value": len(all_tx)},
        {"Metric": "Conflict_rows", "Value": len(all_conflicts)},
        {"Metric": "QC_failures", "Value": ";".join(fatal) if fatal else "NONE"},
        {"Metric": "Interpretation", "Value": "annotation_and_gene_length_QC_before_featureCounts"},
    ]
    write_tsv(Path(f"{prefix}_run_qc.tsv"), run_qc, ["Metric", "Value"])
    for row in run_qc:
        print(f"{row['Metric']}\t{row['Value']}")
    if run_qc[0]["Value"] != "PASS":
        raise RuntimeError("FeatureCounts annotation preparation requires review")


if __name__ == "__main__":
    main()

