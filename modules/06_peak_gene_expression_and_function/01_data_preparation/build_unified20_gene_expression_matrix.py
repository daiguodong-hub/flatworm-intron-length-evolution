#!/usr/bin/env python3
"""Build a strand-aware long gene-expression table from STAR GeneCounts.

This first expression step intentionally stays within each library/reference.
It does not treat libraries from different BioProjects as biological replicates
and it does not compare raw CPM values directly between species.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path


SPECIAL_ROWS = {"N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"}
INVALID_GENE_IDS = {"MissingGeneID", "NA", ".", ""}


def args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--mapping-manifest", required=True, type=Path)
    p.add_argument("--mapping-qc", required=True, type=Path)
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


def selected_column(inferred: str) -> tuple[int, str]:
    if inferred == "STAR_column3_dominant":
        return 2, "STAR_column3"
    if inferred == "STAR_column4_dominant":
        return 3, "STAR_column4"
    if inferred == "unstranded":
        return 1, "STAR_column2_unstranded"
    raise ValueError(f"Unresolved library strandedness: {inferred}")


def parse_counts(path: Path, column: int) -> tuple[dict[str, int], dict[str, int]]:
    genes: dict[str, int] = {}
    special: dict[str, int] = {}
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line_no, line in enumerate(handle, 1):
            f = line.rstrip("\r\n").split("\t")
            if len(f) != 4:
                raise ValueError(f"{path}: line {line_no} has {len(f)} columns; expected 4")
            try:
                value = int(f[column])
            except ValueError as exc:
                raise ValueError(f"{path}: non-integer count at line {line_no}") from exc
            if value < 0:
                raise ValueError(f"{path}: negative count at line {line_no}")
            gene = f[0]
            if gene in SPECIAL_ROWS:
                special[gene] = value
            elif gene in INVALID_GENE_IDS:
                raise ValueError(
                    f"{path}: STAR emitted invalid gene identifier {gene!r}; "
                    "the index annotation lacks a usable gene_id attribute"
                )
            elif gene in genes:
                raise ValueError(f"{path}: duplicate gene ID {gene}")
            else:
                genes[gene] = value
    if len(genes) < 100:
        raise ValueError(f"Only {len(genes)} valid gene IDs in {path}; expected at least 100")
    return genes, special


def nonzero_percentiles(values: dict[str, int]) -> dict[str, float]:
    result = {gene: 0.0 for gene in values}
    grouped: dict[int, list[str]] = defaultdict(list)
    for gene, value in values.items():
        if value > 0:
            grouped[value].append(gene)
    n = sum(len(v) for v in grouped.values())
    if n == 0:
        return result
    before = 0
    for value in sorted(grouped):
        genes = grouped[value]
        average_rank = before + (len(genes) + 1) / 2.0
        percentile = average_rank / n
        for gene in genes:
            result[gene] = percentile
        before += len(genes)
    return result


def main() -> None:
    a = args()
    manifest = read_tsv(a.mapping_manifest.resolve())
    qc_rows = read_tsv(a.mapping_qc.resolve())
    a.outdir.mkdir(parents=True, exist_ok=True)
    prefix = a.outdir / a.prefix

    conflicts: list[dict[str, str]] = []
    if len(manifest) != a.expected_libraries:
        conflicts.append({"Library": "ALL", "Reason": "unexpected_manifest_library_count", "Detail": str(len(manifest))})
    if len(qc_rows) != a.expected_libraries:
        conflicts.append({"Library": "ALL", "Reason": "unexpected_qc_library_count", "Detail": str(len(qc_rows))})

    manifest_ids = [r.get("Library", "").strip() for r in manifest]
    qc_ids = [r.get("Library", "").strip() for r in qc_rows]
    for ids, source in ((manifest_ids, "manifest"), (qc_ids, "mapping_qc")):
        for lib, count in Counter(ids).items():
            if not lib or count != 1:
                conflicts.append({"Library": lib or "BLANK", "Reason": f"duplicate_or_blank_{source}_library", "Detail": str(count)})
    qc_by_library = {r["Library"].strip(): r for r in qc_rows if r.get("Library", "").strip()}

    expression_rows: list[dict] = []
    library_qc: list[dict] = []
    gene_sets: dict[str, list[tuple[str, set[str]]]] = defaultdict(list)
    analysis_counts = Counter()

    for row in manifest:
        lib = row.get("Library", "").strip()
        q = qc_by_library.get(lib)
        if q is None:
            conflicts.append({"Library": lib, "Reason": "missing_mapping_qc", "Detail": "NA"})
            continue
        mapping_status = q.get("Status", "").strip()
        tier = "MAIN" if mapping_status == "PASS" else ("SENSITIVITY_ONLY" if mapping_status == "WARN" else "EXCLUDED")
        inferred = q.get("Inferred_library_strand", "").strip()
        try:
            col, col_label = selected_column(inferred)
        except ValueError as exc:
            conflicts.append({"Library": lib, "Reason": "unresolved_strandedness", "Detail": str(exc)})
            continue
        count_path = Path(row.get("STAR_gene_counts", "")).expanduser().resolve()
        if not count_path.is_file() or count_path.stat().st_size == 0:
            conflicts.append({"Library": lib, "Reason": "missing_or_empty_gene_counts", "Detail": str(count_path)})
            continue
        try:
            counts, special = parse_counts(count_path, col)
        except Exception as exc:
            conflicts.append({"Library": lib, "Reason": "gene_count_parse_failure", "Detail": f"{type(exc).__name__}: {exc}"})
            continue
        assigned = sum(counts.values())
        if assigned <= 0:
            conflicts.append({"Library": lib, "Reason": "zero_assigned_gene_counts", "Detail": str(count_path)})
            continue
        percentiles = nonzero_percentiles(counts)
        reference = row.get("Reference_code", "").strip()
        gene_sets[reference].append((lib, set(counts)))
        analysis_counts[tier] += 1
        for gene, count in counts.items():
            cpm = count * 1_000_000.0 / assigned
            expression_rows.append({
                "Group": row.get("Group", ""), "Species_code": row.get("Species_code", ""),
                "Reference_code": reference, "Stage": row.get("Stage", ""),
                "BioProject": row.get("BioProject", ""), "BioSample": row.get("BioSample", ""),
                "Library": lib, "Mapping_status": mapping_status, "Analysis_tier": tier,
                "Gene_ID": gene, "Selected_count_column": col_label,
                "Raw_count": count, "Assigned_gene_counts_library": assigned,
                "CPM": f"{cpm:.10g}", "Log2_CPM_plus_0_5": f"{math.log2(cpm + 0.5):.10g}",
                "Within_library_expression_percentile_nonzero": f"{percentiles[gene]:.10g}",
                "Expressed_ge1": "YES" if count >= 1 else "NO",
                "Expressed_ge10": "YES" if count >= 10 else "NO",
            })
        library_qc.append({
            "Group": row.get("Group", ""), "Species_code": row.get("Species_code", ""),
            "Reference_code": reference, "Stage": row.get("Stage", ""),
            "BioProject": row.get("BioProject", ""), "Library": lib,
            "Mapping_status": mapping_status, "Analysis_tier": tier,
            "Inferred_library_strand": inferred, "Selected_count_column": col_label,
            "Gene_IDs": len(counts), "Assigned_gene_counts": assigned,
            "Genes_count_ge1": sum(v >= 1 for v in counts.values()),
            "Genes_count_ge10": sum(v >= 10 for v in counts.values()),
            "N_unmapped": special.get("N_unmapped", 0),
            "N_multimapping": special.get("N_multimapping", 0),
            "N_noFeature": special.get("N_noFeature", 0),
            "N_ambiguous": special.get("N_ambiguous", 0),
            "Status": "PASS" if tier != "EXCLUDED" else "EXCLUDED_MAPPING_FAIL",
        })

    universe_rows: list[dict] = []
    for reference, entries in sorted(gene_sets.items()):
        baseline_lib, baseline = entries[0]
        all_equal = True
        for lib, genes in entries[1:]:
            if genes != baseline:
                all_equal = False
                conflicts.append({
                    "Library": lib, "Reason": "gene_universe_differs_within_reference",
                    "Detail": f"reference={reference};baseline={baseline_lib};missing={len(baseline-genes)};extra={len(genes-baseline)}",
                })
        universe_rows.append({
            "Reference_code": reference, "Libraries": len(entries),
            "Gene_IDs_baseline": len(baseline),
            "Gene_universe_identical_across_libraries": "YES" if all_equal else "NO",
            "Baseline_library": baseline_lib,
        })

    fatal = len(conflicts)
    write_tsv(Path(f"{prefix}_gene_expression_long.tsv"), expression_rows, [
        "Group", "Species_code", "Reference_code", "Stage", "BioProject", "BioSample",
        "Library", "Mapping_status", "Analysis_tier", "Gene_ID", "Selected_count_column",
        "Raw_count", "Assigned_gene_counts_library", "CPM", "Log2_CPM_plus_0_5",
        "Within_library_expression_percentile_nonzero", "Expressed_ge1", "Expressed_ge10",
    ])
    write_tsv(Path(f"{prefix}_library_qc.tsv"), library_qc, [
        "Group", "Species_code", "Reference_code", "Stage", "BioProject", "Library",
        "Mapping_status", "Analysis_tier", "Inferred_library_strand", "Selected_count_column",
        "Gene_IDs", "Assigned_gene_counts", "Genes_count_ge1", "Genes_count_ge10",
        "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous", "Status",
    ])
    write_tsv(Path(f"{prefix}_reference_gene_universe_qc.tsv"), universe_rows, [
        "Reference_code", "Libraries", "Gene_IDs_baseline",
        "Gene_universe_identical_across_libraries", "Baseline_library",
    ])
    write_tsv(Path(f"{prefix}_conflicts.tsv"), conflicts, ["Library", "Reason", "Detail"])
    write_tsv(Path(f"{prefix}_analysis_parameters.tsv"), [
        {"Parameter": "Normalization", "Value": "assigned-gene-count CPM; log2(CPM+0.5); nonzero within-library percentile"},
        {"Parameter": "Strand_selection", "Value": "STAR mapping-QC inferred dominant column; unstranded uses column 2"},
        {"Parameter": "Cross_species_rule", "Value": "do not directly compare raw counts or CPM between species"},
        {"Parameter": "Replicate_rule", "Value": "do not treat different BioProjects as biological replicates"},
    ], ["Parameter", "Value"])
    run_qc = [
        {"Metric": "Run_status", "Value": "PASS" if fatal == 0 and len(library_qc) == a.expected_libraries else "REVIEW_REQUIRED"},
        {"Metric": "Libraries_expected", "Value": a.expected_libraries},
        {"Metric": "Libraries_processed", "Value": len(library_qc)},
        {"Metric": "Libraries_MAIN", "Value": analysis_counts["MAIN"]},
        {"Metric": "Libraries_SENSITIVITY_ONLY", "Value": analysis_counts["SENSITIVITY_ONLY"]},
        {"Metric": "Libraries_EXCLUDED", "Value": analysis_counts["EXCLUDED"]},
        {"Metric": "Reference_codes", "Value": len(gene_sets)},
        {"Metric": "Gene_library_rows", "Value": len(expression_rows)},
        {"Metric": "Conflict_rows", "Value": fatal},
        {"Metric": "Interpretation", "Value": "expression_measurement_and_strand_QC_not_cross_species_DE"},
    ]
    write_tsv(Path(f"{prefix}_run_qc.tsv"), run_qc, ["Metric", "Value"])
    for row in run_qc:
        print(f"{row['Metric']}\t{row['Value']}")
    if run_qc[0]["Value"] != "PASS":
        raise RuntimeError("Gene-expression matrix requires review; inspect conflicts and library QC")


if __name__ == "__main__":
    main()
