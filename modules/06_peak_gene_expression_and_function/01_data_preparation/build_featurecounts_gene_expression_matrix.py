#!/usr/bin/env python3
"""Combine per-library featureCounts outputs into a normalized long table."""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--mapping-manifest", required=True, type=Path)
    p.add_argument("--mapping-qc", required=False, type=Path)
    p.add_argument("--annotation-qc", required=True, type=Path)
    p.add_argument("--gene-lengths", required=True, type=Path)
    p.add_argument("--counts-dir", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--prefix", required=True)
    p.add_argument("--expected-libraries", type=int, default=20)
    return p.parse_args()


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(path)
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


def percentiles_nonzero(counts: dict[str, int]) -> dict[str, float]:
    result = {g: 0.0 for g in counts}
    groups: dict[int, list[str]] = defaultdict(list)
    for gene, value in counts.items():
        if value > 0:
            groups[value].append(gene)
    n = sum(map(len, groups.values()))
    before = 0
    for value in sorted(groups):
        genes = groups[value]
        rank = before + (len(genes) + 1) / 2.0
        for gene in genes:
            result[gene] = rank / n if n else 0.0
        before += len(genes)
    return result


def parse_featurecounts(path: Path) -> tuple[dict[str, int], dict[str, int]]:
    rows: list[list[str]] = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            if raw.startswith("#") or not raw.strip():
                continue
            rows.append(raw.rstrip("\r\n").split("\t"))
    if len(rows) < 2 or rows[0][:6] != ["Geneid", "Chr", "Start", "End", "Strand", "Length"]:
        raise ValueError(f"Invalid featureCounts table: {path}")
    if len(rows[0]) != 7:
        raise ValueError(f"Expected one BAM count column in {path}; found {len(rows[0]) - 6}")
    counts: dict[str, int] = {}
    lengths: dict[str, int] = {}
    for f in rows[1:]:
        if len(f) != 7:
            raise ValueError(f"Malformed featureCounts row in {path}")
        gene = f[0]
        if gene in counts:
            raise ValueError(f"Duplicate gene ID {gene} in {path}")
        lengths[gene] = int(f[5])
        counts[gene] = int(f[6])
        if lengths[gene] <= 0 or counts[gene] < 0:
            raise ValueError(f"Invalid length/count for {gene} in {path}")
    return counts, lengths


def parse_summary(path: Path) -> dict[str, int]:
    rows = read_tsv(path)
    if "Status" not in rows[0] or len(rows[0]) != 2:
        raise ValueError(f"Invalid featureCounts summary: {path}")
    count_col = next(x for x in rows[0] if x != "Status")
    return {x["Status"]: int(x[count_col]) for x in rows}


def selected_strand(inferred: str) -> tuple[int, str]:
    if inferred == "STAR_column3_dominant":
        return 1, "forward_stranded"
    if inferred == "STAR_column4_dominant":
        return 2, "reverse_stranded"
    if inferred == "unstranded":
        return 0, "unstranded"
    raise ValueError(f"Unresolved strand: {inferred}")


def main() -> None:
    a = parse_args()
    manifest = read_tsv(a.mapping_manifest.resolve())
    mapping_qc = read_tsv(a.mapping_qc.resolve()) if a.mapping_qc else []
    annotation_qc = read_tsv(a.annotation_qc.resolve())
    gene_lengths_rows = read_tsv(a.gene_lengths.resolve())
    a.outdir.mkdir(parents=True, exist_ok=True)
    prefix = a.outdir / a.prefix

    q_by_lib = {x["Library"]: x for x in mapping_qc}
    annotation_by_ref = {x["Reference_code"]: x for x in annotation_qc}
    expected: dict[str, dict[str, int]] = defaultdict(dict)
    for row in gene_lengths_rows:
        expected[row["Reference_code"]][row["Gene_ID"]] = int(row["Union_feature_length_bp"])

    conflicts: list[dict[str, str]] = []
    long_rows: list[dict] = []
    library_rows: list[dict] = []
    gene_sets: dict[str, list[tuple[str, set[str]]]] = defaultdict(list)
    final_tiers = Counter()

    if len(manifest) != a.expected_libraries:
        conflicts.append({"Library": "ALL", "Reason": "unexpected_manifest_rows", "Detail": str(len(manifest))})
    manifest_libraries = [x.get("Library", "").strip() for x in manifest]
    duplicate_libraries = sorted({x for x in manifest_libraries if x and manifest_libraries.count(x) > 1})
    for lib in duplicate_libraries:
        conflicts.append({"Library": lib, "Reason": "duplicate_manifest_library", "Detail": "Library must be unique"})

    for meta in manifest:
        lib = meta["Library"].strip()
        ref = meta["Reference_code"].strip()
        q = q_by_lib.get(lib)
        if (a.mapping_qc and q is None) or ref not in annotation_by_ref or ref not in expected:
            conflicts.append({"Library": lib, "Reason": "missing_metadata_or_annotation", "Detail": ref})
            continue
        try:
            q = q or {}
            inferred_strand = (q.get("Inferred_library_strand") or meta.get("Inferred_library_strand", "")).strip()
            strand_code, strand_label = selected_strand(inferred_strand)
            count_file = a.counts_dir / f"{lib}.featureCounts.txt"
            counts, lengths = parse_featurecounts(count_file)
            summary = parse_summary(Path(str(count_file) + ".summary"))
        except Exception as exc:
            conflicts.append({"Library": lib, "Reason": "featurecounts_parse_failure", "Detail": f"{type(exc).__name__}: {exc}"})
            continue

        exp_genes = set(expected[ref])
        obs_genes = set(counts)
        if exp_genes != obs_genes:
            conflicts.append({"Library": lib, "Reason": "gene_universe_mismatch", "Detail": f"missing={len(exp_genes-obs_genes)};extra={len(obs_genes-exp_genes)}"})
            continue
        length_mismatch = sum(lengths[g] != expected[ref][g] for g in exp_genes)
        if length_mismatch:
            conflicts.append({"Library": lib, "Reason": "gene_length_mismatch", "Detail": str(length_mismatch)})
            continue

        counted_fragments = sum(counts.values())
        assigned = summary.get("Assigned", counted_fragments)
        if counted_fragments != assigned:
            conflicts.append({
                "Library": lib,
                "Reason": "assigned_count_mismatch",
                "Detail": f"feature_table_sum={counted_fragments};summary_Assigned={assigned}",
            })
            continue
        total = sum(summary.values())
        assigned_pct = 100.0 * assigned / total if total else 0.0
        mapping_status = (q.get("Status") or meta.get("Mapping_QC_status") or meta.get("Mapping_status") or "FAIL").strip()
        source_tier = meta.get("Analysis_tier", "").strip()
        if mapping_status == "FAIL" or source_tier == "EXCLUDED":
            mapping_tier = "EXCLUDED"
        elif source_tier == "MAIN" and mapping_status == "PASS":
            mapping_tier = "MAIN"
        else:
            mapping_tier = "SENSITIVITY_ONLY"
        count_status = "PASS" if assigned_pct >= 10 else ("WARN" if assigned_pct >= 5 else "FAIL")
        if mapping_tier == "EXCLUDED" or count_status == "FAIL":
            final_tier = "EXCLUDED"
        elif mapping_tier == "SENSITIVITY_ONLY" or count_status == "WARN":
            final_tier = "SENSITIVITY_ONLY"
        else:
            final_tier = "MAIN"
        final_tiers[final_tier] += 1

        cpm_den = counted_fragments
        rpk = {g: counts[g] / (lengths[g] / 1000.0) for g in counts}
        rpk_sum = sum(rpk.values())
        pct = percentiles_nonzero(counts)
        feature_source = annotation_by_ref[ref]["Feature_source"]
        for gene in sorted(counts):
            cpm = counts[gene] * 1_000_000.0 / cpm_den if cpm_den else 0.0
            tpm = rpk[gene] * 1_000_000.0 / rpk_sum if rpk_sum else 0.0
            long_rows.append({
                "Group": meta["Group"], "Species_code": meta["Species_code"],
                "Reference_code": ref, "Stage": meta["Stage"],
                "BioProject": meta.get("BioProject", ""), "BioSample": meta.get("BioSample", ""),
                "Source_dataset": meta.get("Source_dataset", ""),
                "Master_biological_sample": meta.get("Master_biological_sample", ""),
                "Run_accessions": meta.get("Run_accessions", ""),
                "Library": lib, "Mapping_status": mapping_status,
                "FeatureCounts_status": count_status, "Analysis_tier": final_tier,
                "Strand_mode": strand_label, "Feature_source": feature_source,
                "Gene_ID": gene, "Gene_union_length_bp": lengths[gene],
                "Raw_fragment_count": counts[gene], "Assigned_fragments_library": assigned,
                "CPM": f"{cpm:.10g}", "TPM": f"{tpm:.10g}",
                "Log2_CPM_plus_0_5": f"{math.log2(cpm+0.5):.10g}",
                "Within_library_expression_percentile_nonzero": f"{pct[gene]:.10g}",
                "Expressed_ge1": "YES" if counts[gene] >= 1 else "NO",
                "Expressed_ge10": "YES" if counts[gene] >= 10 else "NO",
            })

        gene_sets[ref].append((lib, obs_genes))
        library_rows.append({
            "Group": meta["Group"], "Species_code": meta["Species_code"],
            "Reference_code": ref, "Stage": meta["Stage"], "BioProject": meta.get("BioProject", ""),
            "Source_dataset": meta.get("Source_dataset", ""),
            "Master_biological_sample": meta.get("Master_biological_sample", ""),
            "Run_accessions": meta.get("Run_accessions", ""),
            "Library": lib, "Mapping_status": mapping_status, "Inferred_library_strand": inferred_strand,
            "FeatureCounts_strand_code": strand_code, "Strand_mode": strand_label,
            "Feature_source": feature_source, "Gene_IDs": len(counts),
            "Assigned_fragments": assigned, "Total_fragments_in_summary": total,
            "Assigned_percent": f"{assigned_pct:.6f}",
            "Genes_count_ge1": sum(v >= 1 for v in counts.values()),
            "Genes_count_ge10": sum(v >= 10 for v in counts.values()),
            "Mapping_tier": mapping_tier, "FeatureCounts_status": count_status,
            "Final_analysis_tier": final_tier,
            "Unassigned_NoFeatures": summary.get("Unassigned_NoFeatures", 0),
            "Unassigned_Ambiguity": summary.get("Unassigned_Ambiguity", 0),
            "Unassigned_MultiMapping": summary.get("Unassigned_MultiMapping", 0),
            "Unassigned_MappingQuality": summary.get("Unassigned_MappingQuality", 0),
        })

    universe_rows = []
    for ref, entries in sorted(gene_sets.items()):
        base_lib, base = entries[0]
        identical = all(genes == base for _, genes in entries)
        universe_rows.append({"Reference_code": ref, "Libraries": len(entries), "Gene_IDs": len(base), "Identical_across_libraries": "YES" if identical else "NO", "Baseline_library": base_lib})
        if not identical:
            conflicts.append({"Library": ref, "Reason": "within_reference_gene_universe_mismatch", "Detail": "see individual libraries"})

    write_tsv(Path(f"{prefix}_gene_expression_long.tsv"), long_rows, [
        "Group", "Species_code", "Reference_code", "Stage", "BioProject", "BioSample",
        "Source_dataset", "Master_biological_sample", "Run_accessions", "Library",
        "Mapping_status", "FeatureCounts_status", "Analysis_tier", "Strand_mode", "Feature_source",
        "Gene_ID", "Gene_union_length_bp", "Raw_fragment_count", "Assigned_fragments_library",
        "CPM", "TPM", "Log2_CPM_plus_0_5", "Within_library_expression_percentile_nonzero",
        "Expressed_ge1", "Expressed_ge10",
    ])
    write_tsv(Path(f"{prefix}_library_qc.tsv"), library_rows, [
        "Group", "Species_code", "Reference_code", "Stage", "BioProject", "Source_dataset",
        "Master_biological_sample", "Run_accessions", "Library", "Mapping_status",
        "Inferred_library_strand", "FeatureCounts_strand_code", "Strand_mode", "Feature_source", "Gene_IDs",
        "Assigned_fragments", "Total_fragments_in_summary", "Assigned_percent", "Genes_count_ge1",
        "Genes_count_ge10", "Mapping_tier", "FeatureCounts_status", "Final_analysis_tier",
        "Unassigned_NoFeatures", "Unassigned_Ambiguity", "Unassigned_MultiMapping", "Unassigned_MappingQuality",
    ])
    write_tsv(Path(f"{prefix}_reference_gene_universe_qc.tsv"), universe_rows, ["Reference_code", "Libraries", "Gene_IDs", "Identical_across_libraries", "Baseline_library"])
    write_tsv(Path(f"{prefix}_conflicts.tsv"), conflicts, ["Library", "Reason", "Detail"])
    write_tsv(Path(f"{prefix}_analysis_parameters.tsv"), [
        {"Parameter": "Counting_unit", "Value": "properly paired nonchimeric fragments; MAPQ>=10; multimappers excluded"},
        {"Parameter": "Gene_features", "Value": "merged gene-level exon union; CDS fallback only where no exon annotation exists"},
        {"Parameter": "Normalization", "Value": "CPM; union-feature-length TPM; log2(CPM+0.5); nonzero within-library percentile"},
        {"Parameter": "Cross_species_rule", "Value": "use within-library rank or modeled covariates; do not directly compare raw counts"},
        {"Parameter": "Biological_replicate_rule", "Value": "different BioProjects are not biological replicates"},
        {"Parameter": "Assignment_QC", "Value": "PASS >=10%; WARN 5-10%; FAIL <5%"},
    ], ["Parameter", "Value"])
    fatal = len(conflicts)
    run_rows = [
        {"Metric": "Run_status", "Value": "PASS" if fatal == 0 and len(library_rows) == a.expected_libraries else "REVIEW_REQUIRED"},
        {"Metric": "Libraries_expected", "Value": a.expected_libraries},
        {"Metric": "Libraries_processed", "Value": len(library_rows)},
        {"Metric": "Libraries_MAIN", "Value": final_tiers["MAIN"]},
        {"Metric": "Libraries_SENSITIVITY_ONLY", "Value": final_tiers["SENSITIVITY_ONLY"]},
        {"Metric": "Libraries_EXCLUDED", "Value": final_tiers["EXCLUDED"]},
        {"Metric": "Reference_codes", "Value": len(gene_sets)},
        {"Metric": "Gene_library_rows", "Value": len(long_rows)},
        {"Metric": "Conflict_rows", "Value": fatal},
        {"Metric": "Interpretation", "Value": "featureCounts_gene_expression_ready_for_intron_gene_linkage"},
    ]
    write_tsv(Path(f"{prefix}_run_qc.tsv"), run_rows, ["Metric", "Value"])
    for row in run_rows:
        print(f"{row['Metric']}\t{row['Value']}")
    if run_rows[0]["Value"] != "PASS":
        raise RuntimeError("FeatureCounts expression matrix requires review")


if __name__ == "__main__":
    main()
