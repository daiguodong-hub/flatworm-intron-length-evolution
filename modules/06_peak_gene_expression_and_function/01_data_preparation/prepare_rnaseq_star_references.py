#!/usr/bin/env python3
"""Audit RNA-seq genome/GFF pairs and write a STAR reference manifest."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
from collections import Counter
from pathlib import Path


REFERENCE_ROWS = [
    ("Cestoda", "Egra", "EgG1", "primary", "EgG1_genomic.fasta", "EgG1_genome.gff"),
    ("Cestoda", "Emul", "Emul", "primary", "Emul_genome.fasta", "Emul_genome1.gff"),
    ("Cestoda", "Hmic", "Hmic", "primary", "Hmic_genomic.fasta", "Hmic_genomic.gff"),
    ("Cestoda", "Thyd", "Thyd", "primary", "Thyd_genomic.fasta", "Thyd_genomic1.gff"),
    ("Trematoda", "Csin", "Csin", "primary", "Csin_genomic.fasta", "Csin_genomic.gff"),
    ("Trematoda", "Sjap", "Sjap", "primary", "Sjap_genomic.fasta", "Sjap_genomic.gff"),
]


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def read_fasta(path: Path):
    lengths: dict[str, int] = {}
    current = None
    length = 0
    duplicate_ids = 0
    invalid_lines = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if current is not None:
                    if current in lengths:
                        duplicate_ids += 1
                    else:
                        lengths[current] = length
                current = line[1:].strip().split()[0] if line[1:].strip() else ""
                length = 0
                if not current:
                    invalid_lines += 1
            else:
                seq = re.sub(r"\s+", "", line)
                if current is None and seq:
                    invalid_lines += 1
                length += len(seq)
        if current is not None:
            if current in lengths:
                duplicate_ids += 1
            else:
                lengths[current] = length
    return lengths, duplicate_ids, invalid_lines


def read_gff(path: Path, fasta_lengths: dict[str, int]):
    features = Counter()
    seqids = set()
    malformed = 0
    invalid_coordinates = 0
    out_of_bounds = 0
    exon_parent = 0
    exon_transcript_id = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) != 9:
                malformed += 1
                continue
            seqid, _, feature, start, end, _, _, _, attrs = fields
            seqids.add(seqid)
            features[feature] += 1
            try:
                start_i, end_i = int(start), int(end)
                if start_i < 1 or end_i < start_i:
                    invalid_coordinates += 1
                elif seqid in fasta_lengths and end_i > fasta_lengths[seqid]:
                    out_of_bounds += 1
            except ValueError:
                invalid_coordinates += 1
            if feature == "exon":
                if re.search(r"(?:^|;)Parent=", attrs):
                    exon_parent += 1
                if re.search(r'(?:^|[;\s])transcript_id[ =]"?', attrs):
                    exon_transcript_id += 1
    if exon_parent > 0 and exon_parent >= exon_transcript_id:
        parent_tag = "Parent"
    elif exon_transcript_id > 0:
        parent_tag = "transcript_id"
    else:
        parent_tag = "UNRESOLVED"
    return features, seqids, malformed, invalid_coordinates, out_of_bounds, parent_tag


def sa_index_n_bases(genome_size: int) -> int:
    if genome_size <= 0:
        return 14
    return min(14, max(3, int(math.floor(math.log2(genome_size) / 2 - 1))))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome-dir", default="~/Analysis/data/genome")
    parser.add_argument("--gff-dir", default="~/Analysis/data/gff")
    parser.add_argument("--output-dir", default="./rnaseq_star_reference_preparation_v1")
    args = parser.parse_args()

    genome_dir = Path(args.genome_dir).expanduser().resolve()
    gff_dir = Path(args.gff_dir).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    manifest_path = output_dir / "All_species_RNAseq_star_reference_manifest.tsv"
    qc_path = output_dir / "All_species_RNAseq_star_reference_qc.tsv"
    run_qc_path = output_dir / "All_species_RNAseq_star_reference_run_qc.tsv"

    manifest_fields = [
        "Group", "RNA_species_code", "Reference_code", "Reference_role",
        "Genome_fasta", "Annotation_gff", "GFF_parent_tag",
        "Genome_size_bp", "Genome_SA_index_N_bases", "SJDB_overhang", "Status",
    ]
    qc_fields = [
        "Group", "RNA_species_code", "Reference_code", "Genome_fasta", "Annotation_gff",
        "Genome_sequences", "Genome_size_bp", "Duplicate_fasta_seqids", "Invalid_fasta_lines",
        "GFF_seqids", "Matched_GFF_seqids", "Missing_GFF_seqids", "GFF_seqid_match_percent",
        "Genes", "Transcripts", "mRNAs", "Exons", "CDS", "Malformed_GFF_rows",
        "Invalid_coordinates", "Out_of_bounds_features", "GFF_parent_tag", "Status", "Reason",
    ]

    manifest_rows = []
    qc_rows = []
    for group, rna_code, ref_code, role, genome_name, gff_name in REFERENCE_ROWS:
        genome = genome_dir / genome_name
        gff = gff_dir / gff_name
        reasons = []
        if not genome.is_file() or genome.stat().st_size == 0:
            reasons.append("missing_or_empty_genome")
        if not gff.is_file() or gff.stat().st_size == 0:
            reasons.append("missing_or_empty_gff")

        lengths = {}
        dup_seqids = invalid_fasta = 0
        features = Counter()
        gff_seqids = set()
        malformed = invalid_coords = out_of_bounds = 0
        parent_tag = "UNRESOLVED"
        if not reasons:
            lengths, dup_seqids, invalid_fasta = read_fasta(genome)
            features, gff_seqids, malformed, invalid_coords, out_of_bounds, parent_tag = read_gff(gff, lengths)
            missing = sorted(gff_seqids.difference(lengths))
            matched = len(gff_seqids) - len(missing)
            match_pct = 100.0 * matched / len(gff_seqids) if gff_seqids else 0.0
            if not lengths:
                reasons.append("no_fasta_sequences")
            if dup_seqids:
                reasons.append("duplicate_fasta_seqids")
            if invalid_fasta:
                reasons.append("invalid_fasta")
            if not gff_seqids:
                reasons.append("no_gff_features")
            if missing:
                reasons.append("gff_seqids_missing_from_genome")
            if features["exon"] == 0:
                reasons.append("no_exons")
            if features["CDS"] == 0:
                reasons.append("no_CDS")
            if malformed:
                reasons.append("malformed_gff_rows")
            if invalid_coords:
                reasons.append("invalid_coordinates")
            if out_of_bounds:
                reasons.append("out_of_bounds_features")
            if parent_tag == "UNRESOLVED":
                reasons.append("unresolved_exon_parent_tag")
        else:
            missing = []
            matched = 0
            match_pct = 0.0

        genome_size = sum(lengths.values())
        status = "PASS" if not reasons else "FAIL"
        qc_rows.append({
            "Group": group, "RNA_species_code": rna_code, "Reference_code": ref_code,
            "Genome_fasta": str(genome), "Annotation_gff": str(gff),
            "Genome_sequences": len(lengths), "Genome_size_bp": genome_size,
            "Duplicate_fasta_seqids": dup_seqids, "Invalid_fasta_lines": invalid_fasta,
            "GFF_seqids": len(gff_seqids), "Matched_GFF_seqids": matched,
            "Missing_GFF_seqids": len(missing), "GFF_seqid_match_percent": f"{match_pct:.6f}",
            "Genes": features["gene"], "Transcripts": features["transcript"],
            "mRNAs": features["mRNA"], "Exons": features["exon"], "CDS": features["CDS"],
            "Malformed_GFF_rows": malformed, "Invalid_coordinates": invalid_coords,
            "Out_of_bounds_features": out_of_bounds, "GFF_parent_tag": parent_tag,
            "Status": status, "Reason": ";".join(reasons) if reasons else "OK",
        })
        manifest_rows.append({
            "Group": group, "RNA_species_code": rna_code, "Reference_code": ref_code,
            "Reference_role": role, "Genome_fasta": str(genome), "Annotation_gff": str(gff),
            "GFF_parent_tag": parent_tag, "Genome_size_bp": genome_size,
            "Genome_SA_index_N_bases": sa_index_n_bases(genome_size),
            "SJDB_overhang": 149, "Status": status,
        })

    with manifest_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=manifest_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(manifest_rows)
    with qc_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=qc_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(qc_rows)

    pass_count = sum(row["Status"] == "PASS" for row in qc_rows)
    final_status = "PASS" if pass_count == len(qc_rows) else "FAIL"
    with run_qc_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows([
            ["Metric", "Value"],
            ["References_expected", len(REFERENCE_ROWS)],
            ["References_passed", pass_count],
            ["References_failed", len(REFERENCE_ROWS) - pass_count],
            ["Egra_reference", "EgG1"],
            ["SJDB_overhang", 149],
            ["Final_status", final_status],
        ])

    print(f"Reference QC: {pass_count}/{len(qc_rows)} passed")
    print(f"Manifest: {manifest_path}")
    print(f"QC table: {qc_path}")
    if final_status != "PASS":
        raise SystemExit("ERROR: reference QC failed; do not build STAR indices")


if __name__ == "__main__":
    main()
