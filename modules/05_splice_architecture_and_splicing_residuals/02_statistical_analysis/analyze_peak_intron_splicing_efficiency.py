#!/usr/bin/env python3
"""Pilot, species-balanced analysis of peak-intron splicing evidence.

The script deliberately separates descriptive intron-level summaries from
inference whose replicate unit is the species.  Stage comparisons are labelled
exploratory because one library per stage is not a biological replicate.
"""

from __future__ import annotations

import argparse
import itertools
import math
from pathlib import Path

import numpy as np
import pandas as pd


REQUIRED = [
    "Group", "Species_code", "Stage", "Library", "Mapping_status",
    "Analysis_tier", "Intron_ID", "Protein_ID", "Intron_length",
    "Peak_class", "Junction_unique_reads", "Unspliced_mean",
    "Total_unique_evidence", "Splicing_efficiency",
    "Intron_retention_fraction", "Callable_ge5", "Callable_ge10",
    "Callable_ge20",
]

CONTRASTS = {
    "Cestoda": [("P73", "P34"), ("P73", "OTHER"), ("P34", "OTHER")],
    "Trematoda": [("P34", "OTHER")],
}


def args_parser() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--evidence", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--prefix", default="All_species_peak_splicing_pilot")
    p.add_argument("--thresholds", default="5,10,20")
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20260906)
    p.add_argument("--chunksize", type=int, default=150000)
    p.add_argument(
        "--include-tiers", default="MAIN",
        help="Comma-separated Analysis_tier values to include (default: MAIN)",
    )
    p.add_argument(
        "--expected-input-rows", type=int, default=None,
        help="Optional exact input-row count used only as an integrity check",
    )
    return p.parse_args()


def fmt(x: float) -> str:
    return "NA" if not np.isfinite(x) else f"{x:.8g}"


def exact_signflip_p(values: np.ndarray) -> float:
    """Exact two-sided sign-flip test on the mean; suitable for small n."""
    x = values[np.isfinite(values)]
    n = len(x)
    if n == 0:
        return math.nan
    if n > 20:
        rng = np.random.default_rng(99173)
        signs = rng.choice((-1.0, 1.0), size=(200000, n))
        null = np.abs((signs * x).mean(axis=1))
        obs = abs(x.mean())
        return float((np.sum(null >= obs - 1e-15) + 1) / (len(null) + 1))
    else:
        signs = np.array(list(itertools.product((-1.0, 1.0), repeat=n)))
        null = np.abs((signs * x).mean(axis=1))
    obs = abs(x.mean())
    return float(np.sum(null >= obs - 1e-15) / len(null))


def bootstrap_mean_ci(values: np.ndarray, nboot: int, rng) -> tuple[float, float]:
    x = values[np.isfinite(values)]
    if len(x) < 2:
        return math.nan, math.nan
    idx = rng.integers(0, len(x), size=(nboot, len(x)))
    means = x[idx].mean(axis=1)
    return tuple(np.quantile(means, [0.025, 0.975]))


def load_selected(path: Path, chunksize: int) -> pd.DataFrame:
    chunks = []
    for chunk in pd.read_csv(
        path, sep="\t", usecols=REQUIRED, chunksize=chunksize,
        dtype={
            "Group": "category", "Species_code": "category", "Stage": "category",
            "Library": "category", "Mapping_status": "category",
            "Analysis_tier": "category", "Peak_class": "category",
            "Intron_ID": "string", "Protein_ID": "string",
        }, low_memory=False,
    ):
        chunks.append(chunk)
    if not chunks:
        raise RuntimeError("Evidence table contains no data rows")
    df = pd.concat(chunks, ignore_index=True)
    for col in ["Intron_length", "Junction_unique_reads", "Unspliced_mean",
                "Total_unique_evidence", "Splicing_efficiency",
                "Intron_retention_fraction"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def class_summary(d: pd.DataFrame, threshold: int) -> pd.DataFrame:
    rows = []
    keys = ["Group", "Species_code", "Stage", "Library", "Peak_class"]
    for key, g in d.groupby(keys, observed=True):
        se = g["Splicing_efficiency"].to_numpy(float)
        ir = g["Intron_retention_fraction"].to_numpy(float)
        rows.append(dict(zip(keys, key), Threshold=threshold, N_introns=len(g),
            Mean_SE=np.mean(se), Median_SE=np.median(se), Q1_SE=np.quantile(se, .25),
            Q3_SE=np.quantile(se, .75), Mean_IR=np.mean(ir), Median_IR=np.median(ir),
            Fraction_SE_ge_0_90=np.mean(se >= .90), Fraction_SE_lt_0_50=np.mean(se < .50),
            Median_total_evidence=np.median(g["Total_unique_evidence"])))
    return pd.DataFrame(rows)


def library_contrasts(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    idcols = ["Threshold", "Group", "Species_code", "Stage", "Library"]
    for key, g in summary.groupby(idcols, observed=True):
        med = g.set_index("Peak_class")["Median_SE"].to_dict()
        mean = g.set_index("Peak_class")["Mean_SE"].to_dict()
        group = str(key[1])
        for a, b in CONTRASTS.get(group, []):
            if a in med and b in med:
                rows.append(dict(zip(idcols, key), Contrast=f"{a}_minus_{b}",
                    Class_A=a, Class_B=b, Median_SE_difference=med[a]-med[b],
                    Mean_SE_difference=mean[a]-mean[b]))
    return pd.DataFrame(rows)


def species_inference(lc: pd.DataFrame, nboot: int, seed: int):
    # Equal weight to stages/libraries within a species, then equal weight to species.
    species = (lc.groupby(["Threshold", "Group", "Species_code", "Contrast"],
                          observed=True)[["Median_SE_difference", "Mean_SE_difference"]]
                 .mean().reset_index())
    rows = []
    loo = []
    rng = np.random.default_rng(seed)
    for key, g in species.groupby(["Threshold", "Group", "Contrast"], observed=True):
        x = g["Median_SE_difference"].to_numpy(float)
        lo, hi = bootstrap_mean_ci(x, nboot, rng)
        rows.append({"Threshold": key[0], "Group": key[1], "Contrast": key[2],
                     "N_species": len(x), "Mean_species_median_difference": np.mean(x),
                     "Median_species_median_difference": np.median(x),
                     "Bootstrap95_low": lo, "Bootstrap95_high": hi,
                     "Exact_signflip_P": exact_signflip_p(x),
                     "Species_positive": int(np.sum(x > 0)),
                     "Species_negative": int(np.sum(x < 0)),
                     "Species_zero": int(np.sum(x == 0))})
        for sp in g["Species_code"].astype(str):
            z = g.loc[g["Species_code"].astype(str) != sp, "Median_SE_difference"].to_numpy(float)
            loo.append({"Threshold": key[0], "Group": key[1], "Contrast": key[2],
                        "Left_out_species": sp, "N_species_retained": len(z),
                        "Mean_difference_after_removal": np.mean(z) if len(z) else math.nan,
                        "Direction_after_removal": "POSITIVE" if len(z) and np.mean(z) > 0 else
                            ("NEGATIVE" if len(z) and np.mean(z) < 0 else "ZERO_OR_NA")})
    return species, pd.DataFrame(rows), pd.DataFrame(loo)


def stage_pairs(d: pd.DataFrame, threshold: int):
    """Exploratory paired-intron comparisons: non-adult minus adult."""
    rows = []
    contrast_rows = []
    for (group, sp), g in d.groupby(["Group", "Species_code"], observed=True):
        stage_text = g["Stage"].astype(str).str.lower()
        adults = sorted(g.loc[stage_text.str.startswith("adult"), "Stage"].astype(str).unique())
        larvae = sorted(g.loc[~stage_text.str.startswith("adult"), "Stage"].astype(str).unique())
        for adult in adults:
            for larva in larvae:
                q = g[g["Stage"].astype(str).isin([adult, larva])]
                # Average replicate libraries within each stage, if present.
                p = (q.groupby(["Intron_ID", "Peak_class", "Stage"], observed=True)
                       ["Splicing_efficiency"].mean().unstack("Stage"))
                if adult not in p or larva not in p:
                    continue
                p = p.dropna(subset=[adult, larva]).copy()
                p["Delta"] = p[larva] - p[adult]
                class_delta = {}
                for cls, cg in p.groupby(level="Peak_class", observed=True):
                    x = cg["Delta"].to_numpy(float)
                    class_delta[str(cls)] = np.median(x)
                    rows.append({"Threshold": threshold, "Group": str(group),
                        "Species_code": str(sp), "Adult_stage": adult,
                        "Nonadult_stage": larva, "Peak_class": str(cls),
                        "N_paired_introns": len(x), "Mean_delta_nonadult_minus_adult": np.mean(x),
                        "Median_delta_nonadult_minus_adult": np.median(x),
                        "Fraction_delta_positive": np.mean(x > 0),
                        "Interpretation_scope": "EXPLORATORY_NO_BIOLOGICAL_REPLICATION"})
                for a, b in CONTRASTS.get(str(group), []):
                    if a in class_delta and b in class_delta:
                        contrast_rows.append({"Threshold": threshold, "Group": str(group),
                            "Species_code": str(sp), "Adult_stage": adult,
                            "Nonadult_stage": larva, "Contrast": f"{a}_minus_{b}",
                            "Difference_of_median_stage_deltas": class_delta[a]-class_delta[b],
                            "Interpretation_scope": "EXPLORATORY_NO_BIOLOGICAL_REPLICATION"})
    return pd.DataFrame(rows), pd.DataFrame(contrast_rows)


def main() -> None:
    a = args_parser()
    a.outdir.mkdir(parents=True, exist_ok=True)
    thresholds = sorted({int(x) for x in a.thresholds.split(",")})
    if any(x not in (5, 10, 20) for x in thresholds):
        raise ValueError("Thresholds must be selected from 5,10,20")
    include_tiers = {x.strip().upper() for x in a.include_tiers.split(",") if x.strip()}
    if not include_tiers:
        raise ValueError("--include-tiers must contain at least one tier")
    print("[1/4] Loading evidence table", flush=True)
    df = load_selected(a.evidence, a.chunksize)
    main_df = df[(df["Analysis_tier"].astype(str).str.upper().isin(include_tiers)) &
                 np.isfinite(df["Splicing_efficiency"])].copy()
    if main_df.empty:
        raise RuntimeError("No finite observations in the selected analysis tiers")

    summaries, stage_summaries, stage_contrasts = [], [], []
    print("[2/4] Calculating threshold-specific summaries", flush=True)
    for t in thresholds:
        call_col = f"Callable_ge{t}"
        d = main_df[main_df[call_col].astype(str).str.upper() == "YES"].copy()
        s = class_summary(d, t)
        summaries.append(s)
        ss, sc = stage_pairs(d, t)
        stage_summaries.append(ss)
        stage_contrasts.append(sc)
    summary = pd.concat(summaries, ignore_index=True)
    lc = library_contrasts(summary)
    species, inference, loo = species_inference(lc, a.bootstrap, a.seed)
    stage_summary = pd.concat(stage_summaries, ignore_index=True)
    stage_contrast = pd.concat(stage_contrasts, ignore_index=True)

    print("[3/4] Writing outputs", flush=True)
    outputs = {
        "library_class_summary": summary,
        "library_contrasts": lc,
        "species_balanced_contrasts": species,
        "group_contrast_summary": inference,
        "leave_one_species_out": loo,
        "stage_paired_summary": stage_summary,
        "stage_paired_contrasts": stage_contrast,
    }
    for suffix, table in outputs.items():
        table.to_csv(a.outdir / f"{a.prefix}_{suffix}.tsv", sep="\t", index=False,
                     na_rep="NA")

    params = pd.DataFrame([
        ("Input", str(a.evidence)), ("Input_rows", len(df)),
        ("Analysis_tiers", ";".join(sorted(include_tiers))),
        ("Analysis_rows_with_finite_SE", len(main_df)),
        ("Coverage_thresholds", ";".join(map(str, thresholds))),
        ("Primary_threshold", 10), ("Peak34_definition", "30-39 bp"),
        ("Peak73_definition", "68-78 bp"),
        ("Inference_unit", "species-balanced library median contrast"),
        ("Species_test", "exact two-sided sign-flip test"),
        ("Bootstrap_replicates", a.bootstrap), ("Random_seed", a.seed),
        ("Stage_analysis", "exploratory paired introns; no biological-replicate claim"),
    ], columns=["Parameter", "Value"])
    params.to_csv(a.outdir / f"{a.prefix}_analysis_parameters.tsv", sep="\t", index=False)

    expected = a.expected_input_rows is None or len(df) == a.expected_input_rows
    expected_label = ("NOT_SET" if a.expected_input_rows is None
                      else str(a.expected_input_rows))
    qc = pd.DataFrame([
        ("Input_rows", len(df)),
        ("Expected_input_rows", expected_label),
        ("Expected_input_rows_check", "PASS" if expected else "REVIEW"),
        ("Analysis_tiers", ";".join(sorted(include_tiers))),
        ("Analysis_libraries", main_df["Library"].nunique()),
        ("Analysis_species", main_df["Species_code"].nunique()),
        ("Missing_peak_class", int(df["Peak_class"].isna().sum())),
        ("Finite_SE_outside_0_1", int(((main_df["Splicing_efficiency"] < 0) |
                                      (main_df["Splicing_efficiency"] > 1)).sum())),
        ("Primary_group_contrasts", len(inference[inference["Threshold"] == 10])),
        ("Run_status", "PASS" if len(inference) and
             not ((main_df["Splicing_efficiency"] < 0) |
                  (main_df["Splicing_efficiency"] > 1)).any() else "REVIEW_REQUIRED"),
    ], columns=["Metric", "Value"])
    qc.to_csv(a.outdir / f"{a.prefix}_run_qc.tsv", sep="\t", index=False)
    print("[4/4] PASS", flush=True)


if __name__ == "__main__":
    main()
