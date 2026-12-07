#!/usr/bin/env python3
"""Summarize STAR Log.final.out and SJ.out.tab for each RNA-seq library."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def parse_star_log(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if "|" not in line:
                continue
            key, value = line.split("|", 1)
            values[key.strip()] = value.strip()
    return values


def integer(value: str | None) -> int:
    if not value:
        return 0
    return int(float(value.replace(",", "")))


def decimal(value: str | None) -> float:
    if not value:
        return 0.0
    return float(value.replace("%", "").replace(",", ""))


def parse_sj(path: Path) -> dict[str, int]:
    result = {
        "junction_rows": 0,
        "annotated_junction_rows": 0,
        "novel_junction_rows": 0,
        "canonical_junction_rows": 0,
        "junctions_unique_ge1": 0,
        "junctions_unique_ge3": 0,
        "junctions_unique_ge5": 0,
        "junctions_unique_ge10": 0,
        "annotated_unique_support": 0,
        "novel_unique_support": 0,
        "multi_support": 0,
    }
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 9:
                continue
            annotated = fields[5] == "1"
            motif = integer(fields[4])
            unique = integer(fields[6])
            multi = integer(fields[7])
            result["junction_rows"] += 1
            if annotated:
                result["annotated_junction_rows"] += 1
                result["annotated_unique_support"] += unique
            else:
                result["novel_junction_rows"] += 1
                result["novel_unique_support"] += unique
            if motif in {1, 2, 3, 4, 5, 6}:
                result["canonical_junction_rows"] += 1
            result["multi_support"] += multi
            if unique >= 1:
                result["junctions_unique_ge1"] += 1
            if unique >= 3:
                result["junctions_unique_ge3"] += 1
            if unique >= 5:
                result["junctions_unique_ge5"] += 1
            if unique >= 10:
                result["junctions_unique_ge10"] += 1
    return result


def parse_gene_counts(path: Path) -> tuple[int, int, int, float, str]:
    unstranded = strand1 = strand2 = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle, start=1):
            if line_number <= 4:
                continue
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 4:
                continue
            unstranded += integer(fields[1])
            strand1 += integer(fields[2])
            strand2 += integer(fields[3])
    strand_total = strand1 + strand2
    strand1_fraction = strand1 / strand_total if strand_total else 0.0
    if strand_total == 0:
        inferred = "unresolved"
    elif strand1_fraction >= 0.80:
        inferred = "STAR_column3_dominant"
    elif strand1_fraction <= 0.20:
        inferred = "STAR_column4_dominant"
    else:
        inferred = "unstranded"
    return unstranded, strand1, strand2, strand1_fraction, inferred


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--run-qc", required=True)
    args = parser.parse_args()

    with open(args.manifest, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    output_fields = [
        "Group", "Species_code", "Reference_code", "Stage", "Library",
        "Input_read_pairs", "Uniquely_mapped_reads", "Uniquely_mapped_percent",
        "Multi_locus_percent", "Too_many_loci_percent", "Unmapped_mismatch_percent",
        "Unmapped_too_short_percent", "Unmapped_other_percent", "Mismatch_rate_percent",
        "Splices_total", "Splices_annotated", "Annotated_splice_percent",
        "GT_AG_splices", "GC_AG_splices", "AT_AC_splices", "Noncanonical_splices",
        "Junction_rows", "Annotated_junction_rows", "Novel_junction_rows",
        "Canonical_junction_rows", "Junctions_unique_ge1", "Junctions_unique_ge3",
        "Junctions_unique_ge5", "Junctions_unique_ge10", "Annotated_unique_support",
        "Novel_unique_support", "Multi_support", "BAM_size_bytes", "Status", "Reason",
        "Gene_counts_unstranded", "Gene_counts_STAR_column3", "Gene_counts_STAR_column4",
        "STAR_column3_fraction", "Inferred_library_strand",
    ]

    output_rows = []
    for row in rows:
        log_path = Path(row["STAR_final_log"])
        sj_path = Path(row["STAR_junctions"])
        gene_count_path = Path(row["STAR_gene_counts"])
        bam_path = Path(row["Sorted_BAM"])
        reasons = []
        if not log_path.is_file():
            reasons.append("missing_STAR_final_log")
        if not sj_path.is_file():
            reasons.append("missing_SJ_out_tab")
        if not bam_path.is_file() or bam_path.stat().st_size == 0:
            reasons.append("missing_or_empty_BAM")
        if not gene_count_path.is_file() or gene_count_path.stat().st_size == 0:
            reasons.append("missing_or_empty_gene_counts")
        if reasons:
            log = {}
            sj = parse_sj(sj_path) if sj_path.is_file() else parse_sj_empty()
        else:
            log = parse_star_log(log_path)
            sj = parse_sj(sj_path)
        if gene_count_path.is_file():
            gene_unstranded, gene_s1, gene_s2, s1_fraction, inferred_strand = parse_gene_counts(gene_count_path)
        else:
            gene_unstranded = gene_s1 = gene_s2 = 0
            s1_fraction, inferred_strand = 0.0, "unresolved"

        unique_pct = decimal(log.get("Uniquely mapped reads %"))
        total_splices = integer(log.get("Number of splices: Total"))
        annotated_splices = integer(log.get("Number of splices: Annotated (sjdb)"))
        annotated_pct = 100.0 * annotated_splices / total_splices if total_splices else 0.0
        if not reasons:
            if unique_pct < 30.0:
                status = "FAIL"
                reasons.append("unique_mapping_below_30_percent")
            elif unique_pct < 50.0:
                status = "WARN"
                reasons.append("unique_mapping_30_to_50_percent")
            elif total_splices == 0:
                status = "FAIL"
                reasons.append("no_spliced_alignments")
            else:
                status = "PASS"
        else:
            status = "FAIL"

        output_rows.append({
            "Group": row["Group"], "Species_code": row["Species_code"],
            "Reference_code": row["Reference_code"], "Stage": row["Stage"],
            "Library": row["Library"],
            "Input_read_pairs": integer(log.get("Number of input reads")),
            "Uniquely_mapped_reads": integer(log.get("Uniquely mapped reads number")),
            "Uniquely_mapped_percent": f"{unique_pct:.4f}",
            "Multi_locus_percent": f"{decimal(log.get('% of reads mapped to multiple loci')):.4f}",
            "Too_many_loci_percent": f"{decimal(log.get('% of reads mapped to too many loci')):.4f}",
            "Unmapped_mismatch_percent": f"{decimal(log.get('% of reads unmapped: too many mismatches')):.4f}",
            "Unmapped_too_short_percent": f"{decimal(log.get('% of reads unmapped: too short')):.4f}",
            "Unmapped_other_percent": f"{decimal(log.get('% of reads unmapped: other')):.4f}",
            "Mismatch_rate_percent": f"{decimal(log.get('Mismatch rate per base, %')):.4f}",
            "Splices_total": total_splices, "Splices_annotated": annotated_splices,
            "Annotated_splice_percent": f"{annotated_pct:.4f}",
            "GT_AG_splices": integer(log.get("Number of splices: GT/AG")),
            "GC_AG_splices": integer(log.get("Number of splices: GC/AG")),
            "AT_AC_splices": integer(log.get("Number of splices: AT/AC")),
            "Noncanonical_splices": integer(log.get("Number of splices: Non-canonical")),
            "Junction_rows": sj["junction_rows"],
            "Annotated_junction_rows": sj["annotated_junction_rows"],
            "Novel_junction_rows": sj["novel_junction_rows"],
            "Canonical_junction_rows": sj["canonical_junction_rows"],
            "Junctions_unique_ge1": sj["junctions_unique_ge1"],
            "Junctions_unique_ge3": sj["junctions_unique_ge3"],
            "Junctions_unique_ge5": sj["junctions_unique_ge5"],
            "Junctions_unique_ge10": sj["junctions_unique_ge10"],
            "Annotated_unique_support": sj["annotated_unique_support"],
            "Novel_unique_support": sj["novel_unique_support"],
            "Multi_support": sj["multi_support"],
            "BAM_size_bytes": bam_path.stat().st_size if bam_path.is_file() else 0,
            "Status": status, "Reason": ";".join(reasons) if reasons else "OK",
            "Gene_counts_unstranded": gene_unstranded,
            "Gene_counts_STAR_column3": gene_s1,
            "Gene_counts_STAR_column4": gene_s2,
            "STAR_column3_fraction": f"{s1_fraction:.6f}",
            "Inferred_library_strand": inferred_strand,
        })

    with open(args.output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=output_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(output_rows)

    counts = {label: sum(r["Status"] == label for r in output_rows) for label in ("PASS", "WARN", "FAIL")}
    with open(args.run_qc, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows([
            ["Metric", "Value"], ["Libraries_expected", len(rows)],
            ["Libraries_PASS", counts["PASS"]], ["Libraries_WARN", counts["WARN"]],
            ["Libraries_FAIL", counts["FAIL"]],
            ["Final_status", "PASS" if counts["FAIL"] == 0 else "REVIEW_REQUIRED"],
        ])


def parse_sj_empty() -> dict[str, int]:
    return {
        "junction_rows": 0, "annotated_junction_rows": 0, "novel_junction_rows": 0,
        "canonical_junction_rows": 0, "junctions_unique_ge1": 0,
        "junctions_unique_ge3": 0, "junctions_unique_ge5": 0,
        "junctions_unique_ge10": 0, "annotated_unique_support": 0,
        "novel_unique_support": 0, "multi_support": 0,
    }


if __name__ == "__main__":
    main()
