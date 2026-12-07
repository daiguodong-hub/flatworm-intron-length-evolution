#!/usr/bin/env python3
"""Genome-wide short-intron length landscapes for Cestoda and Trematoda.

The analysis does not treat 34 bp or 73 bp as isolated target lengths.  It
estimates the complete 20--150-bp landscape, separates local enrichment from
the broad length trend, calls data-driven peak candidates, and uses
validation-block bootstrap resampling to quantify the Cestoda two-window and
Trematoda one-window architectures.

Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
import math
import os
import random
import statistics
import sys
from collections import defaultdict

from analyze_50species_genomewide_peak_centers import (
    gaussian_smooth,
    mean,
    quantile,
    read_blocks,
    read_species_meta,
    stream_intron_counts,
    write_tsv,
)


GROUPS = ("Cestoda", "Trematoda")
WINDOWS = {
    "W34_30_39": (30, 39),
    "W73_68_78": (68, 78),
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--intron-detail", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--validation-blocks", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--low", type=int, default=20)
    p.add_argument("--high", type=int, default=150)
    p.add_argument("--narrow-sigma", type=float, default=1.5)
    p.add_argument("--broad-sigma", type=float, default=8.0)
    p.add_argument("--sensitivity-narrow", default="1.0,1.5,2.0")
    p.add_argument("--sensitivity-broad", default="6.0,8.0,10.0")
    p.add_argument("--top-peaks", type=int, default=8)
    p.add_argument("--min-peak-separation", type=int, default=4)
    p.add_argument("--bootstrap", type=int, default=5000)
    p.add_argument("--seed", type=int, default=20260914)
    p.add_argument("--expected-species", type=int, default=50)
    p.add_argument("--expected-cestoda", type=int, default=19)
    p.add_argument("--expected-trematoda", type=int, default=11)
    return p.parse_args()


def parse_float_list(text, label):
    values = []
    for token in text.split(","):
        try:
            value = float(token.strip())
        except ValueError as exc:
            raise RuntimeError(f"Invalid {label}: {token}") from exc
        if value <= 0:
            raise RuntimeError(f"{label} values must be positive")
        values.append(value)
    if not values:
        raise RuntimeError(f"At least one {label} value is required")
    return sorted(set(values))


def fmt(value, digits=10):
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return "NA"
    if isinstance(value, float):
        return f"{value:.{digits}g}"
    return str(value)


def median(values):
    values = list(values)
    return statistics.median(values) if values else None


def group_mapping_audit(species_order, species_group, table_groups):
    """Audit all labels; only focal-lineage disagreements invalidate inference."""
    rows, focal_mismatches, nonfocal_mismatches = [], [], []
    for sp in species_order:
        expected = species_group[sp]
        observed = table_groups.get(sp, set())
        mismatch = observed != {expected}
        focal = expected in GROUPS
        if mismatch:
            (focal_mismatches if focal else nonfocal_mismatches).append(sp)
        rows.append({
            "Species": sp,
            "Metadata_group": expected,
            "Intron_table_groups": ";".join(sorted(observed)) if observed else "NONE",
            "Analysis_role": "FOCAL" if focal else "OUTGROUP",
            "Mapping_status": "MISMATCH" if mismatch else "MATCH",
            "Fatal_for_focal_analysis": "YES" if mismatch and focal else "NO",
        })
    return rows, focal_mismatches, nonfocal_mismatches


def species_curve(counter, total, grid):
    if total <= 0:
        return {x: 0.0 for x in grid}
    return {x: counter[x] / total for x in grid}


def average_curves(curves, grid):
    if not curves:
        raise RuntimeError("Cannot average an empty curve collection")
    return {x: mean(curve[x] for curve in curves) for x in grid}


def make_block_curves(species_curves, species, blocks, grid):
    members = defaultdict(list)
    for sp in species:
        members[blocks[sp]].append(sp)
    curves = {
        block: average_curves([species_curves[sp] for sp in block_species], grid)
        for block, block_species in members.items()
    }
    return curves, members


def landscape(curve, grid, narrow_sigma, broad_sigma):
    narrow = gaussian_smooth(curve, grid, narrow_sigma)
    broad = gaussian_smooth(curve, grid, broad_sigma)
    residual = {x: narrow[x] - broad[x] for x in grid}
    return narrow, broad, residual


def peak_candidates(residual, grid, top_n, min_separation):
    raw = []
    for i, x in enumerate(grid):
        value = residual[x]
        left = residual[grid[i - 1]] if i else float("-inf")
        right = residual[grid[i + 1]] if i + 1 < len(grid) else float("-inf")
        if value > 0 and value >= left and value >= right and (value > left or value > right):
            raw.append((value, x))
    selected = []
    for value, x in sorted(raw, reverse=True):
        if all(abs(x - prior[1]) >= min_separation for prior in selected):
            selected.append((value, x))
        if len(selected) == top_n:
            break
    selected.sort(reverse=True)
    output = []
    for rank, (height, center) in enumerate(selected, 1):
        half = height / 2.0
        low = center
        while low - 1 in residual and residual[low - 1] >= half:
            low -= 1
        high = center
        while high + 1 in residual and residual[high + 1] >= half:
            high += 1
        output.append({
            "Peak_rank": rank,
            "Peak_center_bp": center,
            "Local_excess_height": height,
            "Half_height_low_bp": low,
            "Half_height_high_bp": high,
            "Half_height_width_bp": high - low + 1,
        })
    return output


def window_metrics(curve, narrow, broad, residual, peaks, name, low, high):
    lengths = range(low, high + 1)
    in_window = [p for p in peaks if low <= p["Peak_center_bp"] <= high]
    max_length = max(lengths, key=lambda x: residual[x])
    return {
        "Window": name,
        "Window_low_bp": low,
        "Window_high_bp": high,
        "Raw_probability_mass": sum(curve[x] for x in lengths),
        "Narrow_smoothed_mass": sum(narrow[x] for x in lengths),
        "Broad_background_mass": sum(broad[x] for x in lengths),
        "Signed_local_excess_mass": sum(residual[x] for x in lengths),
        "Positive_local_excess_mass": sum(max(0.0, residual[x]) for x in lengths),
        "Maximum_local_excess": residual[max_length],
        "Maximum_local_excess_length_bp": max_length,
        "Peak_candidate_in_window": "YES" if in_window else "NO",
        "Highest_ranked_peak_in_window": min((p["Peak_rank"] for p in in_window), default=None),
        "Peak_center_in_window_bp": max(
            (p for p in in_window),
            key=lambda p: p["Local_excess_height"],
            default={"Peak_center_bp": None},
        )["Peak_center_bp"],
    }


def bootstrap_landscapes(block_curves, observed, grid, args):
    rng = random.Random(args.seed)
    curve_values = defaultdict(list)
    window_values = defaultdict(list)
    architecture_counts = defaultdict(int)
    peak_center_counts = defaultdict(int)
    block_names = {group: sorted(block_curves[group]) for group in GROUPS}

    for _ in range(args.bootstrap):
        replicate = {}
        replicate_metrics = {}
        flags = {}
        for group in GROUPS:
            names = block_names[group]
            sampled = [block_curves[group][rng.choice(names)] for _ in names]
            curve = average_curves(sampled, grid)
            narrow, broad, residual = landscape(
                curve, grid, args.narrow_sigma, args.broad_sigma
            )
            peaks = peak_candidates(
                residual, grid, args.top_peaks, args.min_peak_separation
            )
            replicate[group] = (curve, narrow, broad, residual)
            for length in grid:
                curve_values[(group, "RAW", length)].append(curve[length])
                curve_values[(group, "NARROW", length)].append(narrow[length])
                curve_values[(group, "RESIDUAL", length)].append(residual[length])
            for name, (low, high) in WINDOWS.items():
                metrics = window_metrics(curve, narrow, broad, residual, peaks, name, low, high)
                replicate_metrics[(group, name)] = metrics
                flags[(group, name)] = metrics["Peak_candidate_in_window"] == "YES"
                center = metrics["Peak_center_in_window_bp"]
                if center is not None:
                    peak_center_counts[(group, name, center)] += 1
                for metric in (
                    "Raw_probability_mass", "Signed_local_excess_mass",
                    "Positive_local_excess_mass", "Maximum_local_excess",
                ):
                    window_values[("GROUP", group, name, metric)].append(metrics[metric])

        for length in grid:
            for curve_type, index in (("RAW", 0), ("NARROW", 1), ("RESIDUAL", 3)):
                difference = replicate["Cestoda"][index][length] - replicate["Trematoda"][index][length]
                curve_values[("Cestoda_minus_Trematoda", curve_type, length)].append(difference)
        for name in WINDOWS:
            for metric in (
                "Raw_probability_mass", "Signed_local_excess_mass",
                "Positive_local_excess_mass", "Maximum_local_excess",
            ):
                difference = (
                    replicate_metrics[("Cestoda", name)][metric]
                    - replicate_metrics[("Trematoda", name)][metric]
                )
                window_values[("CONTRAST", "Cestoda_minus_Trematoda", name, metric)].append(difference)

        cest_two = flags[("Cestoda", "W34_30_39")] and flags[("Cestoda", "W73_68_78")]
        trem_w34_only = flags[("Trematoda", "W34_30_39")] and not flags[("Trematoda", "W73_68_78")]
        architecture_counts["Cestoda_peaks_in_both_windows"] += cest_two
        architecture_counts["Trematoda_W34_peak_without_W73_peak"] += trem_w34_only
        architecture_counts["Joint_Cestoda_two_window_Trematoda_one_window"] += cest_two and trem_w34_only

    curve_ci = []
    for group in (*GROUPS, "Cestoda_minus_Trematoda"):
        for curve_type in ("RAW", "NARROW", "RESIDUAL"):
            for length in grid:
                values = curve_values[(group, curve_type, length)]
                curve_ci.append({
                    "Group_or_contrast": group,
                    "Curve_type": curve_type,
                    "Length_bp": length,
                    "Bootstrap_median": fmt(median(values)),
                    "CI95_low": fmt(quantile(values, 0.025)),
                    "CI95_high": fmt(quantile(values, 0.975)),
                    "Probability_greater_than_zero": fmt(sum(x > 0 for x in values) / len(values)),
                    "Bootstrap_replicates": len(values),
                })

    observed_metrics = {
        (scope, group, row["Window"], metric): row[metric]
        for group in GROUPS
        for row in observed[group]["window_metrics"]
        for scope in ("GROUP",)
        for metric in (
            "Raw_probability_mass", "Signed_local_excess_mass",
            "Positive_local_excess_mass", "Maximum_local_excess",
        )
    }
    for name in WINDOWS:
        for metric in (
            "Raw_probability_mass", "Signed_local_excess_mass",
            "Positive_local_excess_mass", "Maximum_local_excess",
        ):
            observed_metrics[("CONTRAST", "Cestoda_minus_Trematoda", name, metric)] = (
                next(x for x in observed["Cestoda"]["window_metrics"] if x["Window"] == name)[metric]
                - next(x for x in observed["Trematoda"]["window_metrics"] if x["Window"] == name)[metric]
            )

    window_summary = []
    for key, values in sorted(window_values.items()):
        observed_value = observed_metrics[key]
        if observed_value > 0:
            direction_support = sum(x > 0 for x in values) / len(values)
        elif observed_value < 0:
            direction_support = sum(x < 0 for x in values) / len(values)
        else:
            direction_support = None
        low = quantile(values, 0.025)
        high = quantile(values, 0.975)
        window_summary.append({
            "Scope": key[0],
            "Group_or_contrast": key[1],
            "Window": key[2],
            "Metric": key[3],
            "Observed_value": fmt(observed_value),
            "Bootstrap_median": fmt(median(values)),
            "CI95_low": fmt(low),
            "CI95_high": fmt(high),
            "Direction_support": fmt(direction_support),
            "CI_excludes_zero": "YES" if low > 0 or high < 0 else "NO",
            "Bootstrap_replicates": len(values),
        })

    architecture_summary = [
        {
            "Architecture": name,
            "Bootstrap_count": count,
            "Bootstrap_probability": fmt(count / args.bootstrap),
            "Bootstrap_replicates": args.bootstrap,
        }
        for name, count in sorted(architecture_counts.items())
    ]
    center_distribution = [
        {
            "Group": group,
            "Window": window,
            "Peak_center_bp": center,
            "Bootstrap_count": count,
            "Bootstrap_probability": fmt(count / args.bootstrap),
        }
        for (group, window, center), count in sorted(peak_center_counts.items())
    ]
    return curve_ci, window_summary, architecture_summary, center_distribution


def main():
    args = parse_args()
    for path in (args.intron_detail, args.species_meta, args.validation_blocks):
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            raise RuntimeError(f"Missing or empty required file: {path}")
    if args.low < 1 or args.high <= args.low:
        raise RuntimeError("Invalid length range")
    if not (0 < args.narrow_sigma < args.broad_sigma):
        raise RuntimeError("Require 0 < narrow sigma < broad sigma")
    if args.bootstrap < 100:
        raise RuntimeError("Bootstrap replicates must be at least 100")
    narrow_values = parse_float_list(args.sensitivity_narrow, "narrow sigma")
    broad_values = parse_float_list(args.sensitivity_broad, "broad sigma")
    if args.narrow_sigma not in narrow_values:
        narrow_values.append(args.narrow_sigma)
    if args.broad_sigma not in broad_values:
        broad_values.append(args.broad_sigma)
    grid = list(range(args.low, args.high + 1))
    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)), exist_ok=True)

    print("[1/6] Reading metadata and all introns", file=sys.stderr, flush=True)
    species_order, species_group = read_species_meta(args.species_meta)
    blocks, explicitly_mapped = read_blocks(args.validation_blocks, species_order, species_group)
    counts, totals, invalid, table_groups, input_rows = stream_intron_counts(
        args.intron_detail, set(species_order), args.low, args.high
    )
    focal_species = {
        group: [sp for sp in species_order if species_group[sp] == group]
        for group in GROUPS
    }

    print("[2/6] Building species- and block-balanced landscapes", file=sys.stderr, flush=True)
    species_curves = {
        sp: species_curve(counts[sp], totals[sp], grid) for sp in species_order
    }
    frequency_rows = [
        {
            "Species": sp,
            "Group": species_group[sp],
            "Validation_block": blocks[sp],
            "Length_bp": length,
            "Intron_count": counts[sp][length],
            "Genome_fraction": fmt(species_curves[sp][length]),
            "Total_valid_introns": totals[sp],
            "Introns_in_analysis_range": sum(counts[sp].values()),
        }
        for sp in species_order for length in grid
    ]
    block_curves = {}
    block_members = {}
    observed = {}
    landscape_rows = []
    peak_rows = []
    window_rows = []
    for group in GROUPS:
        block_curves[group], block_members[group] = make_block_curves(
            species_curves, focal_species[group], blocks, grid
        )
        curve = average_curves(list(block_curves[group].values()), grid)
        narrow, broad, residual = landscape(curve, grid, args.narrow_sigma, args.broad_sigma)
        peaks = peak_candidates(residual, grid, args.top_peaks, args.min_peak_separation)
        metrics = [
            window_metrics(curve, narrow, broad, residual, peaks, name, low, high)
            for name, (low, high) in WINDOWS.items()
        ]
        observed[group] = {
            "curve": curve, "narrow": narrow, "broad": broad,
            "residual": residual, "peaks": peaks, "window_metrics": metrics,
        }
        for length in grid:
            landscape_rows.append({
                "Group_or_contrast": group,
                "Length_bp": length,
                "Raw_block_balanced_fraction": fmt(curve[length]),
                "Narrow_smoothed_fraction": fmt(narrow[length]),
                "Broad_background_fraction": fmt(broad[length]),
                "Local_excess_fraction": fmt(residual[length]),
                "Species_count": len(focal_species[group]),
                "Validation_block_count": len(block_curves[group]),
            })
        for row in peaks:
            peak_rows.append({"Group": group, **{k: fmt(v) for k, v in row.items()}})
        for row in metrics:
            window_rows.append({
                "Group": group,
                **{k: fmt(v) for k, v in row.items()},
                "Species_count": len(focal_species[group]),
                "Validation_block_count": len(block_curves[group]),
            })

    for length in grid:
        c = observed["Cestoda"]
        t = observed["Trematoda"]
        landscape_rows.append({
            "Group_or_contrast": "Cestoda_minus_Trematoda",
            "Length_bp": length,
            "Raw_block_balanced_fraction": fmt(c["curve"][length] - t["curve"][length]),
            "Narrow_smoothed_fraction": fmt(c["narrow"][length] - t["narrow"][length]),
            "Broad_background_fraction": fmt(c["broad"][length] - t["broad"][length]),
            "Local_excess_fraction": fmt(c["residual"][length] - t["residual"][length]),
            "Species_count": "NA",
            "Validation_block_count": "NA",
        })

    print("[3/6] Smoothing sensitivity", file=sys.stderr, flush=True)
    sensitivity_rows = []
    for group in GROUPS:
        curve = observed[group]["curve"]
        for narrow_sigma in sorted(set(narrow_values)):
            for broad_sigma in sorted(set(broad_values)):
                if narrow_sigma >= broad_sigma:
                    continue
                narrow, broad, residual = landscape(curve, grid, narrow_sigma, broad_sigma)
                peaks = peak_candidates(residual, grid, args.top_peaks, args.min_peak_separation)
                for name, (low, high) in WINDOWS.items():
                    metrics = window_metrics(curve, narrow, broad, residual, peaks, name, low, high)
                    sensitivity_rows.append({
                        "Group": group,
                        "Narrow_sigma_bp": narrow_sigma,
                        "Broad_sigma_bp": broad_sigma,
                        **{k: fmt(v) for k, v in metrics.items()},
                    })

    print(f"[4/6] Validation-block bootstrap ({args.bootstrap} replicates)", file=sys.stderr, flush=True)
    curve_ci, window_summary, architecture_summary, center_distribution = bootstrap_landscapes(
        block_curves, observed, grid, args
    )

    print("[5/6] Writing tables", file=sys.stderr, flush=True)
    prefix = args.out_prefix
    write_tsv(prefix + "_species_length_frequency.tsv", frequency_rows, [
        "Species", "Group", "Validation_block", "Length_bp", "Intron_count",
        "Genome_fraction", "Total_valid_introns", "Introns_in_analysis_range",
    ])
    write_tsv(prefix + "_group_landscape.tsv", landscape_rows, [
        "Group_or_contrast", "Length_bp", "Raw_block_balanced_fraction",
        "Narrow_smoothed_fraction", "Broad_background_fraction",
        "Local_excess_fraction", "Species_count", "Validation_block_count",
    ])
    write_tsv(prefix + "_data_driven_peak_candidates.tsv", peak_rows, [
        "Group", "Peak_rank", "Peak_center_bp", "Local_excess_height",
        "Half_height_low_bp", "Half_height_high_bp", "Half_height_width_bp",
    ])
    window_fields = [
        "Group", "Window", "Window_low_bp", "Window_high_bp",
        "Raw_probability_mass", "Narrow_smoothed_mass", "Broad_background_mass",
        "Signed_local_excess_mass", "Positive_local_excess_mass",
        "Maximum_local_excess", "Maximum_local_excess_length_bp",
        "Peak_candidate_in_window", "Highest_ranked_peak_in_window",
        "Peak_center_in_window_bp", "Species_count", "Validation_block_count",
    ]
    write_tsv(prefix + "_window_metrics.tsv", window_rows, window_fields)
    write_tsv(prefix + "_smoothing_sensitivity.tsv", sensitivity_rows, [
        "Group", "Narrow_sigma_bp", "Broad_sigma_bp", *window_fields[1:-2],
    ])
    write_tsv(prefix + "_bootstrap_curve_ci.tsv", curve_ci, [
        "Group_or_contrast", "Curve_type", "Length_bp", "Bootstrap_median",
        "CI95_low", "CI95_high", "Probability_greater_than_zero",
        "Bootstrap_replicates",
    ])
    write_tsv(prefix + "_bootstrap_window_summary.tsv", window_summary, [
        "Scope", "Group_or_contrast", "Window", "Metric", "Observed_value",
        "Bootstrap_median", "CI95_low", "CI95_high", "Direction_support",
        "CI_excludes_zero", "Bootstrap_replicates",
    ])
    write_tsv(prefix + "_bootstrap_architecture_summary.tsv", architecture_summary, [
        "Architecture", "Bootstrap_count", "Bootstrap_probability", "Bootstrap_replicates",
    ])
    write_tsv(prefix + "_bootstrap_peak_center_distribution.tsv", center_distribution, [
        "Group", "Window", "Peak_center_bp", "Bootstrap_count", "Bootstrap_probability",
    ])

    focal_without_blocks = [
        sp for group in GROUPS for sp in focal_species[group] if sp not in explicitly_mapped
    ]
    missing_species = [sp for sp in species_order if totals[sp] == 0]
    group_audit, focal_group_mismatches, nonfocal_group_mismatches = group_mapping_audit(
        species_order, species_group, table_groups
    )
    write_tsv(prefix + "_group_mapping_audit.tsv", group_audit, [
        "Species", "Metadata_group", "Intron_table_groups", "Analysis_role",
        "Mapping_status", "Fatal_for_focal_analysis",
    ])
    failures = []
    if len(species_order) != args.expected_species:
        failures.append("unexpected_species_count")
    if len(focal_species["Cestoda"]) != args.expected_cestoda:
        failures.append("unexpected_cestoda_count")
    if len(focal_species["Trematoda"]) != args.expected_trematoda:
        failures.append("unexpected_trematoda_count")
    if missing_species:
        failures.append("species_without_valid_introns")
    if focal_without_blocks:
        failures.append("focal_species_without_validation_block")
    if focal_group_mismatches:
        failures.append("focal_table_metadata_group_mismatch")
    if not peak_rows:
        failures.append("no_positive_peak_candidates")

    write_tsv(prefix + "_analysis_parameters.tsv", [
        {"Parameter": "Analysis_question", "Value": "one-window versus two-window short-intron length landscapes"},
        {"Parameter": "Length_range_bp", "Value": f"{args.low}-{args.high}"},
        {"Parameter": "Frequency_denominator", "Value": "all valid introns within each species"},
        {"Parameter": "Species_weighting", "Value": "equal within validation block"},
        {"Parameter": "Block_weighting", "Value": "equal within focal lineage"},
        {"Parameter": "Local_enrichment_definition", "Value": "narrow Gaussian smooth minus broad Gaussian background"},
        {"Parameter": "Primary_narrow_sigma_bp", "Value": args.narrow_sigma},
        {"Parameter": "Primary_broad_sigma_bp", "Value": args.broad_sigma},
        {"Parameter": "Sensitivity_narrow_sigmas_bp", "Value": ",".join(map(str, narrow_values))},
        {"Parameter": "Sensitivity_broad_sigmas_bp", "Value": ",".join(map(str, broad_values))},
        {"Parameter": "Conventional_windows", "Value": "W34=30-39;W73=68-78"},
        {"Parameter": "Bootstrap_unit", "Value": "validation block sampled within lineage"},
        {"Parameter": "Bootstrap_replicates", "Value": args.bootstrap},
        {"Parameter": "Random_seed", "Value": args.seed},
        {"Parameter": "Interpretation_limit", "Value": "describes enrichment landscape; does not alone distinguish mutational input from evolutionary retention"},
    ], ["Parameter", "Value"])
    qc_rows = [
        {"Metric": "Input_rows", "Value": input_rows},
        {"Metric": "Species_in_metadata", "Value": len(species_order)},
        {"Metric": "Species_with_valid_introns", "Value": sum(totals[sp] > 0 for sp in species_order)},
        {"Metric": "Total_valid_introns", "Value": sum(totals.values())},
        {"Metric": "Invalid_or_nonpositive_length_rows", "Value": sum(invalid.values())},
        {"Metric": "Cestoda_species", "Value": len(focal_species["Cestoda"])},
        {"Metric": "Trematoda_species", "Value": len(focal_species["Trematoda"])},
        {"Metric": "Cestoda_validation_blocks", "Value": len(block_curves["Cestoda"])},
        {"Metric": "Trematoda_validation_blocks", "Value": len(block_curves["Trematoda"])},
        {"Metric": "Focal_species_without_validation_block", "Value": ";".join(focal_without_blocks) if focal_without_blocks else "NONE"},
        {"Metric": "Species_without_valid_introns", "Value": ";".join(missing_species) if missing_species else "NONE"},
        {"Metric": "Focal_table_metadata_group_mismatch_species", "Value": ";".join(focal_group_mismatches) if focal_group_mismatches else "NONE"},
        {"Metric": "Nonfocal_table_metadata_group_mismatch_species", "Value": ";".join(nonfocal_group_mismatches) if nonfocal_group_mismatches else "NONE"},
        {"Metric": "Observed_peak_candidate_rows", "Value": len(peak_rows)},
        {"Metric": "Bootstrap_replicates", "Value": args.bootstrap},
        {"Metric": "QC_failures", "Value": ";".join(failures) if failures else "NONE"},
        {"Metric": "Run_status", "Value": "PASS" if not failures else "REVIEW_REQUIRED"},
    ]
    write_tsv(prefix + "_run_qc.tsv", qc_rows, ["Metric", "Value"])
    print("[6/6] Complete", file=sys.stderr, flush=True)
    for row in qc_rows:
        print(f"{row['Metric']}\t{row['Value']}", file=sys.stderr)
    if failures:
        raise RuntimeError("Full-length landscape analysis requires review: " + ";".join(failures))


if __name__ == "__main__":
    main()
