#!/usr/bin/env python3
"""Species-balanced expression comparison of peak-intron genes vs local-length controls.

Primary comparisons:
  Cestoda W34 (30-39 nt) vs genes with only W34-flank introns (20-29, 40-49 nt)
  Cestoda W73 (68-78 nt) vs genes with only W73-flank introns (57-67, 79-89 nt)
  Trematoda W34 (30-39 nt) vs genes with only W34-flank introns (20-29, 40-49 nt)

Genes containing both a focal peak and a flank intron are retained as peak genes;
controls must have a flank intron and no W34/W73 peak intron. Analyses use within-
library expression, then average library effects within species; species are the
biological replication unit. Gene length and transcript intron count are covariates
in the adjusted log2(CPM+0.5) model.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


COMPARISONS = {
    "CEST_W34": ("Cestoda", "W34", "W34_FLANK"),
    "CEST_W73": ("Cestoda", "W73", "W73_FLANK"),
    "TREM_W34": ("Trematoda", "W34", "W34_FLANK"),
}
EXPR_COLS = [
    "Group", "Species_code", "Reference_code", "Stage", "Library",
    "Analysis_tier", "Gene_ID", "Gene_union_length_bp",
    "Log2_CPM_plus_0_5", "Expressed_ge1", "Expressed_ge10",
    "Within_library_expression_percentile_nonzero",
]


def args():
    p = argparse.ArgumentParser()
    p.add_argument("--introns", type=Path, required=True)
    p.add_argument("--transcript-gene-map", type=Path, required=True)
    p.add_argument("--expression", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--prefix", default="All_50_species_peak_expression_local_controls")
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20261019)
    return p.parse_args()


def read_tsv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def exact_signflip(values: np.ndarray) -> float:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n == 0:
        return math.nan
    observed = abs(float(x.mean()))
    if n <= 20:
        extreme = total = 0
        for signs in itertools.product((-1.0, 1.0), repeat=n):
            total += 1
            if abs(float(np.dot(signs, x) / n)) >= observed - 1e-15:
                extreme += 1
        return extreme / total
    rng = np.random.default_rng(20261019)
    signs = rng.choice([-1.0, 1.0], size=(200000, n))
    return float((np.abs((signs * x).mean(axis=1)) >= observed - 1e-15).mean())


def bootstrap_ci(values: np.ndarray, nboot: int, rng) -> tuple[float, float]:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if not len(x):
        return math.nan, math.nan
    sampled = rng.choice(x, size=(nboot, len(x)), replace=True).mean(axis=1)
    return tuple(np.quantile(sampled, [0.025, 0.975]))


def bh(pvalues):
    vals = np.asarray(pvalues, dtype=float)
    out = np.full(len(vals), np.nan)
    idx = np.flatnonzero(np.isfinite(vals))
    if not len(idx):
        return out
    order = idx[np.argsort(vals[idx])]
    q = vals[order] * len(order) / np.arange(1, len(order) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out[order] = np.minimum(q, 1.0)
    return out


def main():
    a = args()
    for p in (a.introns, a.transcript_gene_map, a.expression):
        if not p.is_file() or p.stat().st_size == 0:
            raise SystemExit(f"ERROR: missing/empty input: {p}")
    a.outdir.mkdir(parents=True, exist_ok=True)

    tx_to_gene = {}
    tx_conflicts = 0
    for r in read_tsv(a.transcript_gene_map):
        ref, tx, gene = r.get("Reference_code", ""), r.get("Transcript_ID", ""), r.get("Gene_ID", "")
        if ref and tx and gene:
            key = (ref, tx)
            if key in tx_to_gene and tx_to_gene[key] != gene:
                tx_conflicts += 1
            else:
                tx_to_gene[key] = gene

    # Per reference/gene: intron category membership and largest transcript intron count.
    features = defaultdict(lambda: {"W34": False, "W73": False, "W34_FLANK": False,
                                    "W73_FLANK": False, "total_introns": 0,
                                    "mapped_intron_rows": 0, "all_intron_rows": 0})
    species_group = {}
    intron_rows = mapped_rows = relevant_species_rows = 0
    for r in read_tsv(a.introns):
        species = r.get("Species", "")
        if r.get("Group"):
            species_group[species] = r["Group"]
        if species not in {"Aper", "Csin", "EgG1", "Emul", "Fhep", "Hame", "Hdim", "Hmic",
                           "Sbov", "Scur", "Sgui", "Shae", "Sint", "Sjap", "Sman", "Smat",
                           "Tasi", "Thyd", "Tmul", "Tpi", "Tsag"}:
            continue
        relevant_species_rows += 1
        try:
            length = int(r["Intron_length"])
            total_n = int(r.get("Total_introns", "0") or 0)
        except (ValueError, KeyError):
            continue
        intron_rows += 1
        gene = tx_to_gene.get((species, r.get("Transcript_ID", "")))
        if not gene:
            continue
        mapped_rows += 1
        f = features[(species, gene)]
        f["all_intron_rows"] += 1
        f["mapped_intron_rows"] += 1
        f["total_introns"] = max(f["total_introns"], total_n)
        f["W34"] |= 30 <= length <= 39
        f["W73"] |= 68 <= length <= 78
        f["W34_FLANK"] |= 20 <= length <= 29 or 40 <= length <= 49
        f["W73_FLANK"] |= 57 <= length <= 67 or 79 <= length <= 89

    sets = defaultdict(dict)
    gene_set_rows = []
    mixed_peak_gene_counts = defaultdict(int)
    for comp, (group, peak, flank) in COMPARISONS.items():
        for (species, gene), f in features.items():
            if species_group.get(species) != group:
                continue
            if f["W34"] and f["W73"]:
                mixed_peak_gene_counts[comp] += 1
                continue
            if f[peak]:
                role = "PEAK_GENE"
            elif f[flank] and not f["W34"] and not f["W73"]:
                role = "LOCAL_FLANK_ONLY_CONTROL"
            else:
                continue
            # Store each gene once in a comparison; include group check from species metadata later.
            sets[(comp, species)][gene] = role
            gene_set_rows.append({"Comparison": comp, "Group": group, "Species_code": species,
                                  "Gene_ID": gene, "Role": role,
                                  "Has_W34": int(f["W34"]), "Has_W73": int(f["W73"]),
                                  "Has_W34_flank": int(f["W34_FLANK"]),
                                  "Has_W73_flank": int(f["W73_FLANK"]),
                                  "Max_transcript_total_introns": f["total_introns"]})

    # Read only gene rows required for the comparison. Expression is already normalized per library.
    keep_by_ref = defaultdict(set)
    for (comp, species), roles in sets.items():
        for gene in roles:
            keep_by_ref[species].add(gene)
    expr_rows = []
    missing_expression_ids = 0
    seen_expr = set()
    for chunk in pd.read_csv(a.expression, sep="\t", usecols=lambda c: c in EXPR_COLS,
                             dtype={"Reference_code": str, "Gene_ID": str, "Analysis_tier": str,
                                    "Library": str, "Group": str}, chunksize=250000,
                             low_memory=False):
        missing = set(EXPR_COLS) - set(chunk.columns)
        if missing:
            raise SystemExit(f"ERROR: expression table lacks columns: {sorted(missing)}")
        chunk = chunk[chunk["Gene_ID"].isin(set().union(*keep_by_ref.values()) if keep_by_ref else set())]
        if chunk.empty:
            continue
        chunk = chunk[chunk.apply(lambda r: r["Gene_ID"] in keep_by_ref.get(r["Reference_code"], set()), axis=1)]
        for _, r in chunk.iterrows():
            key = (r["Library"], r["Reference_code"], r["Gene_ID"])
            if key in seen_expr:
                continue
            seen_expr.add(key)
            expr_rows.append({k: r[k] for k in EXPR_COLS})

    expr = pd.DataFrame(expr_rows)
    if expr.empty:
        raise SystemExit("ERROR: no candidate/control genes matched the expression table")
    for c in ("Gene_union_length_bp", "Log2_CPM_plus_0_5",
              "Within_library_expression_percentile_nonzero"):
        expr[c] = pd.to_numeric(expr[c], errors="coerce")
    # FeatureCounts expression flags are serialized as YES/NO in this dataset.
    for c in ("Expressed_ge1", "Expressed_ge10"):
        expr[c] = (expr[c].astype(str).str.strip().str.upper()
                   .map({"YES": 1.0, "NO": 0.0, "TRUE": 1.0, "FALSE": 0.0,
                         "1": 1.0, "0": 0.0}))
    expr["Reference_code"] = expr["Reference_code"].astype(str)
    expr["Gene_ID"] = expr["Gene_ID"].astype(str)

    library_rows = []
    # The expanded-master v2 manifest uses these literal tier labels.
    scopes = [("MAIN", {"MAIN"}), ("INCLUSIVE", {"MAIN", "INCLUSIVE", "SENSITIVITY"})]
    for scope, tiers in scopes:
        dscope = expr[expr["Analysis_tier"].astype(str).str.upper().isin(tiers)]
        for comp, (group, peak, flank) in COMPARISONS.items():
            for (species, lib), g0 in dscope.groupby(["Species_code", "Library"], sort=True):
                roles = sets.get((comp, str(species)), {})
                if not roles:
                    continue
                g = g0[g0["Gene_ID"].map(roles).notna()].copy()
                g["Role"] = g["Gene_ID"].map(roles)
                if set(g["Group"].astype(str)) != {group}:
                    continue
                if g["Role"].nunique() < 2:
                    continue
                g["Y"] = g["Log2_CPM_plus_0_5"]
                g["Length"] = np.log1p(g["Gene_union_length_bp"].clip(lower=1))
                g["Introns"] = g["Gene_ID"].map({gene: f["total_introns"] for (sp, gene), f in features.items() if sp == species})
                g["Introns"] = pd.to_numeric(g["Introns"], errors="coerce")
                g = g.replace([np.inf, -np.inf], np.nan).dropna(subset=["Y", "Length", "Introns"])
                g["Target"] = (g["Role"] == "PEAK_GENE").astype(float)
                raw = float(g.loc[g.Target == 1, "Y"].mean() - g.loc[g.Target == 0, "Y"].mean())
                expressed = float(g.loc[g.Target == 1, "Expressed_ge1"].mean() - g.loc[g.Target == 0, "Expressed_ge1"].mean())
                rank = float(g.loc[g.Target == 1, "Within_library_expression_percentile_nonzero"].median()
                             - g.loc[g.Target == 0, "Within_library_expression_percentile_nonzero"].median())
                X = np.column_stack([np.ones(len(g)), g["Target"].to_numpy(float),
                                     (g["Length"] - g["Length"].mean()).to_numpy(float),
                                     (g["Introns"] - g["Introns"].mean()).to_numpy(float)])
                y = g["Y"].to_numpy(float)
                coef = np.linalg.lstsq(X, y, rcond=None)[0]
                library_rows.append({"Analysis_scope": scope, "Comparison": comp, "Group": group,
                                     "Species_code": str(species), "Library": str(lib),
                                     "Analysis_tier": str(g["Analysis_tier"].iloc[0]),
                                     "Peak_gene_n": int((g.Target == 1).sum()),
                                     "Control_gene_n": int((g.Target == 0).sum()),
                                     "Raw_mean_log2CPM_diff_target_minus_control": raw,
                                     "Adjusted_log2CPM_target_coefficient": float(coef[1]),
                                     "Expressed_ge1_rate_diff_target_minus_control": expressed,
                                     "Nonzero_expression_percentile_median_diff": rank,
                                     "Peak_median_gene_length": float(g.loc[g.Target == 1, "Gene_union_length_bp"].median()),
                                     "Control_median_gene_length": float(g.loc[g.Target == 0, "Gene_union_length_bp"].median()),
                                     "Peak_median_total_introns": float(g.loc[g.Target == 1, "Introns"].median()),
                                     "Control_median_total_introns": float(g.loc[g.Target == 0, "Introns"].median())})

    libs = pd.DataFrame(library_rows)
    if libs.empty:
        raise SystemExit("ERROR: no libraries contained both peak and local-control genes")
    # Average libraries within species first, preventing species with more libraries from dominating.
    outcomes = ["Raw_mean_log2CPM_diff_target_minus_control", "Adjusted_log2CPM_target_coefficient",
                "Expressed_ge1_rate_diff_target_minus_control", "Nonzero_expression_percentile_median_diff"]
    species_rows = []
    summary_rows = []
    rng = np.random.default_rng(a.seed)
    for (scope, comp, group, species), g in libs.groupby(["Analysis_scope", "Comparison", "Group", "Species_code"]):
        row = {"Analysis_scope": scope, "Comparison": comp, "Group": group, "Species_code": species,
               "Libraries": len(g)}
        for out in outcomes:
            row[out] = float(g[out].mean())
        species_rows.append(row)
    sp = pd.DataFrame(species_rows)
    for (scope, comp, group), g in sp.groupby(["Analysis_scope", "Comparison", "Group"]):
        for out in outcomes:
            x = g[out].to_numpy(float)
            lo, hi = bootstrap_ci(x, a.bootstrap, rng)
            summary_rows.append({"Analysis_scope": scope, "Comparison": comp, "Group": group,
                                 "Outcome": out, "N_species": len(x), "Mean_species_effect": float(np.mean(x)),
                                 "Median_species_effect": float(np.median(x)), "Bootstrap95_low": lo,
                                 "Bootstrap95_high": hi, "Exact_signflip_P": exact_signflip(x),
                                 "Species_positive": int((x > 0).sum()), "Species_negative": int((x < 0).sum()),
                                 "Species_zero": int((x == 0).sum())})
    summary = pd.DataFrame(summary_rows)
    summary["BH_Q_within_scope_outcome"] = np.nan
    for (scope, outcome), ix in summary.groupby(["Analysis_scope", "Outcome"]).groups.items():
        summary.loc[ix, "BH_Q_within_scope_outcome"] = bh(summary.loc[ix, "Exact_signflip_P"].to_numpy(float))

    pd.DataFrame(gene_set_rows).to_csv(a.outdir / f"{a.prefix}_gene_sets.tsv", sep="\t", index=False)
    libs.to_csv(a.outdir / f"{a.prefix}_library_contrasts.tsv", sep="\t", index=False)
    sp.to_csv(a.outdir / f"{a.prefix}_species_contrasts.tsv", sep="\t", index=False)
    summary.to_csv(a.outdir / f"{a.prefix}_species_balanced_tests.tsv", sep="\t", index=False)

    qc = [
        ("Run_status", "PASS"),
        ("RNAseq_references_expected", 21),
        ("Intron_rows_in_references", intron_rows),
        ("Intron_rows_mapped_to_gene", mapped_rows),
        ("Intron_row_mapping_rate", f"{mapped_rows / intron_rows:.6f}" if intron_rows else "NA"),
        ("Transcript_gene_map_keys", len(tx_to_gene)),
        ("Transcript_gene_map_conflict_keys", tx_conflicts),
        ("Mixed_W34_W73_peak_genes_excluded_by_comparison", ";".join(f"{k}:{v}" for k, v in sorted(mixed_peak_gene_counts.items()))),
        ("Candidate_control_gene_expression_records", len(expr)),
        ("MAIN_libraries", libs.loc[libs.Analysis_scope == "MAIN", "Library"].nunique()),
        ("INCLUSIVE_libraries", libs.loc[libs.Analysis_scope == "INCLUSIVE", "Library"].nunique()),
        ("Inference_unit", "species; library effects averaged within species"),
        ("Primary_expression_outcome", "adjusted log2(CPM+0.5) target coefficient; within-library model adjusts gene length and total intron count"),
        ("Control_definition", "flank-only genes; exclude any gene containing W34 or W73 peak intron"),
        ("Interpretation", "association only; incomplete transcriptome cohort; not causal evidence"),
    ]
    with (a.outdir / f"{a.prefix}_run_qc.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(["Metric", "Value"]); w.writerows(qc)
    print(f"PASS: comparisons={libs.Comparison.nunique()}; libraries={libs.Library.nunique()}; species={sp.Species_code.nunique()}")
    print(f"Results: {a.outdir}")


if __name__ == "__main__":
    main()
