#!/usr/bin/env python3
"""Test peak-specific splicing efficiency after continuous-length correction.

Each RNA-seq library is corrected independently.  This controls library-wide
coverage, stage and mapping effects before species-balanced inference.

Two complementary baselines are used:
  CONTINUOUS_W*: rolling-median smoothing of exact-length medians among OTHER
                 introns, followed by linear interpolation through peak ranges.
  LOCAL_W*:      linear interpolation between equal-width left and right flanks.
"""

from __future__ import annotations

import argparse
import itertools
import math
from pathlib import Path

import numpy as np
import pandas as pd


REQUIRED = [
    "Group", "Species_code", "Stage", "Library", "Analysis_tier",
    "Intron_length", "Peak_class", "Splicing_efficiency",
    "Callable_ge5", "Callable_ge10", "Callable_ge20",
]
TARGETS = {
    "P34": (30, 39),
    "P73": (68, 78),
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--evidence", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--prefix", required=True)
    p.add_argument("--include-tiers", default="MAIN")
    p.add_argument("--thresholds", default="5,10,20")
    p.add_argument("--continuous-windows", default="5,9,13")
    p.add_argument("--local-flank-widths", default="5,10,15")
    p.add_argument("--primary-continuous-window", type=int, default=9)
    p.add_argument("--primary-local-width", type=int, default=10)
    p.add_argument("--baseline-min-length", type=int, default=20)
    p.add_argument("--baseline-max-length", type=int, default=200)
    p.add_argument("--min-baseline-per-length", type=int, default=10)
    p.add_argument("--min-target-introns", type=int, default=20)
    p.add_argument("--min-flank-introns", type=int, default=20)
    p.add_argument("--bootstrap", type=int, default=10000)
    p.add_argument("--seed", type=int, default=20260911)
    p.add_argument("--chunksize", type=int, default=150000)
    p.add_argument("--expected-input-rows", type=int, default=None)
    return p.parse_args()


def parse_ints(text: str) -> list[int]:
    values = sorted({int(x.strip()) for x in text.split(",") if x.strip()})
    if not values or any(x <= 0 for x in values):
        raise ValueError("Expected a comma-separated list of positive integers")
    return values


def exact_signflip_p(values: np.ndarray) -> float:
    x = values[np.isfinite(values)]
    n = len(x)
    if n == 0:
        return math.nan
    if n <= 20:
        signs = np.asarray(list(itertools.product((-1.0, 1.0), repeat=n)))
        null = np.abs((signs * x).mean(axis=1))
        return float(np.mean(null >= abs(x.mean()) - 1e-15))
    rng = np.random.default_rng(91831)
    signs = rng.choice((-1.0, 1.0), size=(200000, n))
    null = np.abs((signs * x).mean(axis=1))
    return float((np.sum(null >= abs(x.mean()) - 1e-15) + 1) / (len(null) + 1))


def bootstrap_ci(values: np.ndarray, nboot: int, rng) -> tuple[float, float]:
    x = values[np.isfinite(values)]
    if len(x) < 2:
        return math.nan, math.nan
    idx = rng.integers(0, len(x), size=(nboot, len(x)))
    return tuple(np.quantile(x[idx].mean(axis=1), (0.025, 0.975)))


def load_evidence(path: Path, chunksize: int) -> pd.DataFrame:
    chunks = []
    for chunk in pd.read_csv(
        path, sep="\t", usecols=REQUIRED, chunksize=chunksize,
        dtype={
            "Group": "category", "Species_code": "category",
            "Stage": "category", "Library": "category",
            "Analysis_tier": "category", "Peak_class": "category",
        }, low_memory=False,
    ):
        chunks.append(chunk)
    if not chunks:
        raise RuntimeError("Evidence table contains no rows")
    df = pd.concat(chunks, ignore_index=True)
    df["Intron_length"] = pd.to_numeric(df["Intron_length"], errors="coerce")
    df["Splicing_efficiency"] = pd.to_numeric(
        df["Splicing_efficiency"], errors="coerce"
    )
    return df


def continuous_rows(
    g: pd.DataFrame,
    key: tuple,
    threshold: int,
    windows: list[int],
    args: argparse.Namespace,
    failures: list[dict],
) -> list[dict]:
    base = g[
        (g["Peak_class"].astype(str) == "OTHER")
        & g["Intron_length"].between(args.baseline_min_length,
                                      args.baseline_max_length)
    ]
    exact = (base.groupby("Intron_length", observed=True)["Splicing_efficiency"]
                  .agg(["median", "size"]).reset_index())
    exact = exact[exact["size"] >= args.min_baseline_per_length].sort_values(
        "Intron_length"
    )
    output = []
    for window in windows:
        method = f"CONTINUOUS_W{window}"
        if len(exact) < max(window, 4):
            failures.append(failure_row(key, threshold, method,
                                        "TOO_FEW_BASELINE_LENGTHS", len(exact)))
            continue
        smooth = exact["median"].rolling(
            window=window, center=True, min_periods=max(3, window // 2)
        ).median()
        smooth = smooth.interpolate(limit_direction="both")
        x = exact["Intron_length"].to_numpy(float)
        y = smooth.to_numpy(float)
        for peak, (lo, hi) in TARGETS.items():
            target = g[g["Peak_class"].astype(str) == peak]
            if len(target) < args.min_target_introns:
                failures.append(failure_row(key, threshold, method,
                                            f"TOO_FEW_{peak}", len(target)))
                continue
            # Require observed OTHER lengths on both sides of the peak window.
            if not np.any(x < lo) or not np.any(x > hi):
                failures.append(failure_row(key, threshold, method,
                                            f"NO_TWO_SIDED_SUPPORT_{peak}", len(exact)))
                continue
            target_x = target["Intron_length"].to_numpy(float)
            expected = np.interp(target_x, x, y)
            observed = target["Splicing_efficiency"].to_numpy(float)
            residual = observed - expected
            output.append(result_row(
                key, threshold, method, peak, len(target),
                float(np.median(observed)), float(np.median(expected)),
                float(np.median(residual)), float(np.mean(residual)),
                len(base), int(exact["size"].sum()),
                int(np.sum(x < lo)), int(np.sum(x > hi)),
            ))
    return output


def local_rows(
    g: pd.DataFrame,
    key: tuple,
    threshold: int,
    widths: list[int],
    args: argparse.Namespace,
    failures: list[dict],
) -> list[dict]:
    output = []
    lengths = g["Intron_length"]
    for width in widths:
        method = f"LOCAL_W{width}"
        for peak, (lo, hi) in TARGETS.items():
            target = g[g["Peak_class"].astype(str) == peak]
            left = g[(g["Peak_class"].astype(str) == "OTHER")
                     & lengths.between(lo - width, lo - 1)]
            right = g[(g["Peak_class"].astype(str) == "OTHER")
                      & lengths.between(hi + 1, hi + width)]
            if len(target) < args.min_target_introns:
                failures.append(failure_row(key, threshold, method,
                                            f"TOO_FEW_{peak}", len(target)))
                continue
            if len(left) < args.min_flank_introns or len(right) < args.min_flank_introns:
                failures.append(failure_row(
                    key, threshold, method, f"TOO_FEW_FLANKS_{peak}",
                    min(len(left), len(right))))
                continue
            xl = float(left["Intron_length"].median())
            xr = float(right["Intron_length"].median())
            xt = float(target["Intron_length"].median())
            yl = float(left["Splicing_efficiency"].median())
            yr = float(right["Splicing_efficiency"].median())
            expected = yl + (yr - yl) * (xt - xl) / (xr - xl)
            observed = target["Splicing_efficiency"].to_numpy(float)
            residual = observed - expected
            output.append(result_row(
                key, threshold, method, peak, len(target),
                float(np.median(observed)), expected,
                float(np.median(residual)), float(np.mean(residual)),
                len(left) + len(right), len(left) + len(right), len(left), len(right),
            ))
    return output


def result_row(key, threshold, method, peak, n, observed, expected,
               median_residual, mean_residual, baseline_n, retained_n,
               left_support, right_support) -> dict:
    group, species, stage, library = map(str, key)
    return {
        "Threshold": threshold, "Method": method, "Group": group,
        "Species_code": species, "Stage": stage, "Library": library,
        "Peak_class": peak, "N_target_introns": n,
        "Median_observed_SE": observed, "Median_expected_SE": expected,
        "Median_SE_residual": median_residual,
        "Mean_SE_residual": mean_residual,
        "Baseline_introns": baseline_n,
        "Retained_baseline_introns": retained_n,
        "Left_support": left_support, "Right_support": right_support,
    }


def failure_row(key, threshold, method, reason, observed) -> dict:
    group, species, stage, library = map(str, key)
    return {
        "Threshold": threshold, "Method": method, "Group": group,
        "Species_code": species, "Stage": stage, "Library": library,
        "Reason": reason, "Observed_count": observed,
    }


def species_tables(library: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    species = (library.groupby(
        ["Threshold", "Method", "Group", "Species_code", "Peak_class"],
        observed=True,
    )[["Median_SE_residual", "Mean_SE_residual"]].mean().reset_index())

    contrasts = []
    for key, g in species.groupby(
        ["Threshold", "Method", "Group", "Species_code"], observed=True
    ):
        med = g.set_index("Peak_class")["Median_SE_residual"].to_dict()
        mean = g.set_index("Peak_class")["Mean_SE_residual"].to_dict()
        if str(key[2]) == "Cestoda" and "P73" in med and "P34" in med:
            contrasts.append({
                "Threshold": key[0], "Method": key[1], "Group": key[2],
                "Species_code": key[3], "Contrast": "P73_minus_P34",
                "Median_residual_difference": med["P73"] - med["P34"],
                "Mean_residual_difference": mean["P73"] - mean["P34"],
            })
    return species, pd.DataFrame(contrasts)


def infer(species: pd.DataFrame, contrasts: pd.DataFrame,
          nboot: int, seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    test_frames = []
    peak_tests = species[
        ((species["Group"].astype(str) == "Cestoda")
         & species["Peak_class"].astype(str).isin(["P34", "P73"]))
        | ((species["Group"].astype(str) == "Trematoda")
           & (species["Peak_class"].astype(str) == "P34"))
    ].copy()
    peak_tests["Test"] = peak_tests["Peak_class"].astype(str) + "_residual_vs_zero"
    peak_tests["Effect"] = peak_tests["Median_SE_residual"]
    test_frames.append(peak_tests[[
        "Threshold", "Method", "Group", "Species_code", "Test", "Effect"
    ]])
    if not contrasts.empty:
        c = contrasts.copy()
        c["Test"] = c["Contrast"] + "_adjusted"
        c["Effect"] = c["Median_residual_difference"]
        test_frames.append(c[[
            "Threshold", "Method", "Group", "Species_code", "Test", "Effect"
        ]])
    tests = pd.concat(test_frames, ignore_index=True)

    rng = np.random.default_rng(seed)
    summary_rows, loo_rows = [], []
    for key, g in tests.groupby(["Threshold", "Method", "Group", "Test"],
                                observed=True):
        x = g["Effect"].to_numpy(float)
        lo, hi = bootstrap_ci(x, nboot, rng)
        summary_rows.append({
            "Threshold": key[0], "Method": key[1], "Group": key[2],
            "Test": key[3], "N_species": len(x),
            "Mean_species_effect": float(np.mean(x)),
            "Median_species_effect": float(np.median(x)),
            "Bootstrap95_low": lo, "Bootstrap95_high": hi,
            "Exact_signflip_P": exact_signflip_p(x),
            "Species_positive": int(np.sum(x > 0)),
            "Species_negative": int(np.sum(x < 0)),
            "Species_zero": int(np.sum(x == 0)),
        })
        for sp in g["Species_code"].astype(str):
            z = g.loc[g["Species_code"].astype(str) != sp, "Effect"].to_numpy(float)
            effect = float(np.mean(z)) if len(z) else math.nan
            loo_rows.append({
                "Threshold": key[0], "Method": key[1], "Group": key[2],
                "Test": key[3], "Left_out_species": sp,
                "N_species_retained": len(z),
                "Mean_effect_after_removal": effect,
                "Direction_after_removal": "POSITIVE" if effect > 0 else
                    ("NEGATIVE" if effect < 0 else "ZERO_OR_NA"),
            })
    return pd.DataFrame(summary_rows), pd.DataFrame(loo_rows)


def main() -> None:
    a = parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    thresholds = parse_ints(a.thresholds)
    if any(x not in (5, 10, 20) for x in thresholds):
        raise ValueError("Thresholds must be selected from 5,10,20")
    continuous_windows = parse_ints(a.continuous_windows)
    flank_widths = parse_ints(a.local_flank_widths)
    if a.primary_continuous_window not in continuous_windows:
        raise ValueError("Primary continuous window is absent from window list")
    if a.primary_local_width not in flank_widths:
        raise ValueError("Primary local width is absent from flank-width list")
    tiers = {x.strip().upper() for x in a.include_tiers.split(",") if x.strip()}
    if not tiers:
        raise ValueError("No analysis tiers selected")

    print("[1/5] Loading evidence", flush=True)
    df = load_evidence(a.evidence, a.chunksize)
    expected_ok = a.expected_input_rows is None or len(df) == a.expected_input_rows
    selected = df[
        df["Analysis_tier"].astype(str).str.upper().isin(tiers)
        & np.isfinite(df["Intron_length"])
        & np.isfinite(df["Splicing_efficiency"])
    ].copy()
    if selected.empty:
        raise RuntimeError("No finite observations in selected tiers")

    print("[2/5] Fitting within-library length baselines", flush=True)
    result_rows, failures = [], []
    keys = ["Group", "Species_code", "Stage", "Library"]
    for threshold in thresholds:
        callable_col = f"Callable_ge{threshold}"
        d = selected[selected[callable_col].astype(str).str.upper() == "YES"]
        for key, g in d.groupby(keys, observed=True):
            result_rows.extend(continuous_rows(
                g, key, threshold, continuous_windows, a, failures
            ))
            result_rows.extend(local_rows(
                g, key, threshold, flank_widths, a, failures
            ))
    library = pd.DataFrame(result_rows)
    failure_df = pd.DataFrame(failures, columns=[
        "Threshold", "Method", "Group", "Species_code", "Stage", "Library",
        "Reason", "Observed_count",
    ])
    if library.empty:
        raise RuntimeError("All length corrections failed")

    print("[3/5] Species-balanced inference", flush=True)
    species, contrasts = species_tables(library)
    summary, loo = infer(species, contrasts, a.bootstrap, a.seed)
    summary["Primary_method"] = np.where(
        summary["Method"].astype(str).eq(f"CONTINUOUS_W{a.primary_continuous_window}")
        | summary["Method"].astype(str).eq(f"LOCAL_W{a.primary_local_width}"),
        "YES", "NO"
    )

    print("[4/5] Writing outputs", flush=True)
    outputs = {
        "library_peak_residuals": library,
        "species_peak_residuals": species,
        "species_adjusted_contrasts": contrasts,
        "residual_tests": summary,
        "leave_one_species_out": loo,
        "fit_failures": failure_df,
    }
    for suffix, table in outputs.items():
        table.to_csv(a.outdir / f"{a.prefix}_{suffix}.tsv", sep="\t",
                     index=False, na_rep="NA")

    params = pd.DataFrame([
        ("Input", str(a.evidence)), ("Input_rows", len(df)),
        ("Analysis_tiers", ";".join(sorted(tiers))),
        ("Analysis_libraries", selected["Library"].nunique()),
        ("Analysis_species", selected["Species_code"].nunique()),
        ("Thresholds", ";".join(map(str, thresholds))),
        ("Continuous_windows", ";".join(map(str, continuous_windows))),
        ("Primary_continuous_window", a.primary_continuous_window),
        ("Local_flank_widths", ";".join(map(str, flank_widths))),
        ("Primary_local_width", a.primary_local_width),
        ("Baseline_length_range", f"{a.baseline_min_length}-{a.baseline_max_length}"),
        ("Min_baseline_introns_per_exact_length", a.min_baseline_per_length),
        ("Min_target_introns", a.min_target_introns),
        ("Min_flank_introns_per_side", a.min_flank_introns),
        ("Bootstrap_replicates", a.bootstrap), ("Random_seed", a.seed),
        ("Inference_unit", "species-balanced within-library residual"),
    ], columns=["Parameter", "Value"])
    params.to_csv(a.outdir / f"{a.prefix}_analysis_parameters.tsv", sep="\t",
                  index=False)

    primary_methods = {
        f"CONTINUOUS_W{a.primary_continuous_window}",
        f"LOCAL_W{a.primary_local_width}",
    }
    primary = summary[
        (summary["Threshold"] == 10)
        & summary["Method"].astype(str).isin(primary_methods)
    ]
    qc_status = "PASS" if expected_ok and len(primary) >= 8 else "REVIEW_REQUIRED"
    qc = pd.DataFrame([
        ("Input_rows", len(df)),
        ("Expected_input_rows", "NOT_SET" if a.expected_input_rows is None
         else a.expected_input_rows),
        ("Expected_input_rows_check", "PASS" if expected_ok else "REVIEW"),
        ("Analysis_tiers", ";".join(sorted(tiers))),
        ("Analysis_libraries", selected["Library"].nunique()),
        ("Analysis_species", selected["Species_code"].nunique()),
        ("Library_peak_results", len(library)),
        ("Fit_failures", len(failure_df)),
        ("Primary_threshold_tests", len(primary)),
        ("Finite_residuals", int(np.isfinite(library["Median_SE_residual"]).sum())),
        ("Run_status", qc_status),
    ], columns=["Metric", "Value"])
    qc.to_csv(a.outdir / f"{a.prefix}_run_qc.tsv", sep="\t", index=False)
    print(f"[5/5] {qc_status}", flush=True)


if __name__ == "__main__":
    main()
