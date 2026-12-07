#!/usr/bin/env python3
"""Estimate genome-wide intron peak centers and widths across 50 species.

The analysis uses every valid intron in the definitive 50-species intron-detail
table.  It reports raw species distributions, species-balanced focal-clade
curves, validation-block-balanced curves, and validation-block bootstrap
uncertainty.  Cestoda and Trematoda are analysed in parallel without assuming
that their conventional 73-bp and 34-bp labels are exact universal modes.

Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import random
import statistics
import sys
from collections import Counter, defaultdict


NULL = {"", ".", "NA", "N/A", "NONE", "NULL", "NAN"}
FOCAL = {
    "Cestoda": {
        "search_low": 60,
        "search_high": 90,
        "label_length": 73,
        "conventional_low": 68,
        "conventional_high": 78,
    },
    "Trematoda": {
        "search_low": 25,
        "search_high": 45,
        "label_length": 34,
        "conventional_low": 30,
        "conventional_high": 39,
    },
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--intron-detail", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--validation-blocks", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--global-low", type=int, default=20)
    p.add_argument("--global-high", type=int, default=120)
    p.add_argument("--smooth-sigma", type=float, default=1.5)
    p.add_argument("--sensitivity-sigmas", default="1.0,1.5,2.0")
    p.add_argument("--bootstrap", type=int, default=5000)
    p.add_argument("--seed", type=int, default=20260914)
    p.add_argument("--expected-species", type=int, default=50)
    p.add_argument("--expected-cestoda", type=int, default=19)
    p.add_argument("--expected-trematoda", type=int, default=11)
    return p.parse_args()


def require_file(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise RuntimeError(f"Missing or empty required file: {path}")


def require_columns(fieldnames, required, path):
    if fieldnames is None:
        raise RuntimeError(f"Empty TSV: {path}")
    missing = sorted(set(required) - set(fieldnames))
    if missing:
        raise RuntimeError(f"Missing columns in {path}: {', '.join(missing)}")


def parse_int(value):
    token = str(value or "").strip()
    if token.upper() in NULL:
        return None
    try:
        x = float(token)
    except ValueError:
        return None
    if not math.isfinite(x) or abs(x - round(x)) > 1e-8:
        return None
    return int(round(x))


def parse_sigmas(text):
    values = []
    for token in text.split(","):
        try:
            value = float(token.strip())
        except ValueError as exc:
            raise RuntimeError(f"Invalid smoothing sigma: {token}") from exc
        if value <= 0:
            raise RuntimeError("Smoothing sigmas must be positive")
        values.append(value)
    if not values:
        raise RuntimeError("At least one smoothing sigma is required")
    return values


def mean(values):
    values = list(values)
    return statistics.mean(values) if values else None


def median(values):
    values = list(values)
    return statistics.median(values) if values else None


def quantile(values, q):
    values = sorted(x for x in values if x is not None and math.isfinite(x))
    if not values:
        return None
    if len(values) == 1:
        return values[0]
    position = (len(values) - 1) * q
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    if lower == upper:
        return values[lower]
    return values[lower] * (upper - position) + values[upper] * (position - lower)


def fmt(value, digits=6):
    if value is None:
        return "NA"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return f"{value:.{digits}f}"
    return str(value)


def write_tsv(path, rows, fields):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def read_species_meta(path):
    order = []
    groups = {}
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(reader.fieldnames, ["Species", "Group"], path)
        for line_no, row in enumerate(reader, 2):
            species = (row.get("Species") or "").strip()
            group = (row.get("Group") or "").strip()
            if not species or not group:
                raise RuntimeError(f"Blank Species/Group at {path}:{line_no}")
            if species in groups:
                raise RuntimeError(f"Duplicate species in metadata: {species}")
            order.append(species)
            groups[species] = group
    return order, groups


def read_blocks(path, species_order, species_group):
    blocks = {species: species for species in species_order}
    block_groups = {}
    explicitly_mapped = set()
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(reader.fieldnames, ["Species", "Validation_block"], path)
        for line_no, row in enumerate(reader, 2):
            species = (row.get("Species") or "").strip()
            block = (row.get("Validation_block") or "").strip()
            if species not in blocks or not block:
                continue
            blocks[species] = block
            explicitly_mapped.add(species)
            group = species_group[species]
            if block in block_groups and block_groups[block] != group:
                raise RuntimeError(
                    f"Validation block spans focal groups at {path}:{line_no}: {block}"
                )
            block_groups[block] = group
    return blocks, explicitly_mapped


def stream_intron_counts(path, known_species, global_low, global_high):
    counts = defaultdict(Counter)
    totals = Counter()
    invalid_lengths = Counter()
    table_groups = defaultdict(set)
    rows = 0
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(reader.fieldnames, ["Species", "Group", "Intron_length"], path)
        for line_no, row in enumerate(reader, 2):
            rows += 1
            species = (row.get("Species") or "").strip()
            if species not in known_species:
                raise RuntimeError(f"Unknown species at {path}:{line_no}: {species}")
            table_groups[species].add((row.get("Group") or "").strip())
            length = parse_int(row.get("Intron_length"))
            if length is None or length <= 0:
                invalid_lengths[species] += 1
                continue
            totals[species] += 1
            if global_low <= length <= global_high:
                counts[species][length] += 1
    return counts, totals, invalid_lengths, table_groups, rows


def gaussian_smooth(values, grid, sigma):
    radius = max(1, int(math.ceil(4 * sigma)))
    weights = {
        delta: math.exp(-0.5 * (delta / sigma) ** 2)
        for delta in range(-radius, radius + 1)
    }
    result = {}
    for x in grid:
        numerator = 0.0
        denominator = 0.0
        for delta, weight in weights.items():
            y = x + delta
            if y in values:
                numerator += values[y] * weight
                denominator += weight
        result[x] = numerator / denominator if denominator else 0.0
    return result


def first_mode(values, grid):
    if not grid:
        return None
    maximum = max(values.get(x, 0.0) for x in grid)
    return min(x for x in grid if values.get(x, 0.0) == maximum)


def peak_metrics(curve, search_low, search_high, sigma):
    grid = list(range(search_low, search_high + 1))
    smoothed = gaussian_smooth(curve, grid, sigma)
    mode = first_mode(smoothed, grid)
    if mode is None:
        return {
            "Smooth_mode_bp": None,
            "Smooth_mode_fraction": None,
            "Linear_baseline_at_mode": None,
            "Peak_prominence_ratio": None,
            "Peak_excess_fraction": None,
            "Residual_FWHM_bp": None,
            "Residual_halfmax_low": None,
            "Residual_halfmax_high": None,
        }
    left = smoothed[search_low]
    right = smoothed[search_high]
    span = search_high - search_low
    baseline = {
        x: left + (right - left) * (x - search_low) / span for x in grid
    }
    residual = {x: smoothed[x] - baseline[x] for x in grid}
    peak_excess = max(0.0, residual[mode])
    baseline_mode = baseline[mode]
    prominence = smoothed[mode] / baseline_mode if baseline_mode > 0 else None
    half = peak_excess / 2
    if peak_excess <= 0:
        low = high = width = None
    else:
        eligible = {x for x in grid if residual[x] >= half}
        low = mode
        while low - 1 in eligible:
            low -= 1
        high = mode
        while high + 1 in eligible:
            high += 1
        width = high - low + 1
    return {
        "Smooth_mode_bp": mode,
        "Smooth_mode_fraction": smoothed[mode],
        "Linear_baseline_at_mode": baseline_mode,
        "Peak_prominence_ratio": prominence,
        "Peak_excess_fraction": peak_excess,
        "Residual_FWHM_bp": width,
        "Residual_halfmax_low": low,
        "Residual_halfmax_high": high,
    }


def species_curve(counter, total, low, high):
    if total <= 0:
        return {length: 0.0 for length in range(low, high + 1)}
    return {length: counter[length] / total for length in range(low, high + 1)}


def local_curve(counter, low, high):
    denominator = sum(counter[length] for length in range(low, high + 1))
    if denominator <= 0:
        return {length: 0.0 for length in range(low, high + 1)}, 0
    return (
        {length: counter[length] / denominator for length in range(low, high + 1)},
        denominator,
    )


def average_curves(curves, grid):
    return {x: mean(curve[x] for curve in curves) for x in grid}


def block_curves(species_curves, species, blocks, grid):
    members = defaultdict(list)
    for sp in species:
        members[blocks[sp]].append(sp)
    result = {}
    for block, block_species in members.items():
        result[block] = average_curves(
            [species_curves[sp] for sp in block_species], grid
        )
    return result, dict(members)


def bootstrap_blocks(group, block_curve_map, config, sigma, replicates, seed):
    rng = random.Random(seed)
    blocks = sorted(block_curve_map)
    grid = list(range(config["search_low"], config["search_high"] + 1))
    curve_values = {x: [] for x in grid}
    modes = []
    widths = []
    prominences = []
    if not blocks:
        return [], [], []
    for _ in range(replicates):
        sampled = [block_curve_map[rng.choice(blocks)] for _ in blocks]
        curve = average_curves(sampled, grid)
        metrics = peak_metrics(
            curve, config["search_low"], config["search_high"], sigma
        )
        for x in grid:
            curve_values[x].append(curve[x])
        modes.append(metrics["Smooth_mode_bp"])
        if metrics["Residual_FWHM_bp"] is not None:
            widths.append(metrics["Residual_FWHM_bp"])
        if metrics["Peak_prominence_ratio"] is not None:
            prominences.append(metrics["Peak_prominence_ratio"])
    curve_ci = [
        {
            "Group": group,
            "Length_bp": x,
            "Bootstrap_mean_block_balanced_fraction": mean(curve_values[x]),
            "Bootstrap_CI95_low": quantile(curve_values[x], 0.025),
            "Bootstrap_CI95_high": quantile(curve_values[x], 0.975),
            "Bootstrap_replicates": replicates,
        }
        for x in grid
    ]
    mode_counts = Counter(modes)
    mode_distribution = [
        {
            "Group": group,
            "Smooth_mode_bp": mode,
            "Bootstrap_count": count,
            "Bootstrap_probability": count / len(modes),
        }
        for mode, count in sorted(mode_counts.items())
    ]
    summary = [{
        "Group": group,
        "Validation_blocks": len(blocks),
        "Bootstrap_replicates": replicates,
        "Mode_median_bp": median(modes),
        "Mode_CI95_low_bp": quantile(modes, 0.025),
        "Mode_CI95_high_bp": quantile(modes, 0.975),
        "Probability_mode_equals_label_length": (
            mode_counts[config["label_length"]] / len(modes)
        ),
        "Probability_mode_within_conventional_window": sum(
            count for mode, count in mode_counts.items()
            if config["conventional_low"] <= mode <= config["conventional_high"]
        ) / len(modes),
        "FWHM_median_bp": median(widths),
        "FWHM_CI95_low_bp": quantile(widths, 0.025),
        "FWHM_CI95_high_bp": quantile(widths, 0.975),
        "Prominence_ratio_median": median(prominences),
        "Prominence_ratio_CI95_low": quantile(prominences, 0.025),
        "Prominence_ratio_CI95_high": quantile(prominences, 0.975),
    }]
    return curve_ci, mode_distribution, summary


def main():
    args = parse_args()
    for path in (args.intron_detail, args.species_meta, args.validation_blocks):
        require_file(path)
    if args.global_low <= 0 or args.global_high <= args.global_low:
        raise RuntimeError("Invalid global length range")
    if args.smooth_sigma <= 0:
        raise RuntimeError("--smooth-sigma must be positive")
    if args.bootstrap < 100:
        raise RuntimeError("--bootstrap must be at least 100")
    sigmas = parse_sigmas(args.sensitivity_sigmas)
    if args.smooth_sigma not in sigmas:
        sigmas.append(args.smooth_sigma)
        sigmas.sort()

    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)

    print("[1/6] Reading species metadata and validation blocks", file=sys.stderr, flush=True)
    species_order, species_group = read_species_meta(args.species_meta)
    blocks, explicitly_mapped = read_blocks(
        args.validation_blocks, species_order, species_group
    )

    print("[2/6] Streaming all genome-wide introns", file=sys.stderr, flush=True)
    counts, totals, invalid, table_groups, input_rows = stream_intron_counts(
        args.intron_detail,
        set(species_order),
        args.global_low,
        args.global_high,
    )

    print("[3/6] Calculating species distributions and peak metrics", file=sys.stderr, flush=True)
    frequency_rows = []
    species_metric_rows = []
    local_species_curves = {}
    for species in species_order:
        total = totals[species]
        counter = counts[species]
        in_global = sum(counter.values())
        global_grid = list(range(args.global_low, args.global_high + 1))
        genome_curve = species_curve(counter, total, args.global_low, args.global_high)
        global_mode = first_mode(genome_curve, global_grid) if in_global else None
        for length in global_grid:
            frequency_rows.append({
                "Species": species,
                "Group": species_group[species],
                "Validation_block": blocks[species],
                "Length_bp": length,
                "Intron_count": counter[length],
                "Genome_fraction": genome_curve[length],
                "Global_range_fraction": counter[length] / in_global if in_global else None,
                "Total_valid_introns": total,
                "Introns_in_global_range": in_global,
            })

        row = {
            "Species": species,
            "Group": species_group[species],
            "Validation_block": blocks[species],
            "Total_valid_introns": total,
            "Introns_in_global_range": in_global,
            "Global_exact_mode_20_120_bp": global_mode,
            "Focal_analysis": "YES" if species_group[species] in FOCAL else "NO",
        }
        if species_group[species] in FOCAL:
            config = FOCAL[species_group[species]]
            low, high = config["search_low"], config["search_high"]
            curve, local_total = local_curve(counter, low, high)
            local_species_curves[species] = curve
            metrics = peak_metrics(curve, low, high, args.smooth_sigma)
            exact_mode = first_mode(curve, list(range(low, high + 1))) if local_total else None
            row.update({
                "Search_window": f"{low}-{high}",
                "Introns_in_search_window": local_total,
                "Exact_mode_in_search_window_bp": exact_mode,
                "Label_length_bp": config["label_length"],
                "Label_length_count": counter[config["label_length"]],
                "Label_length_local_fraction": (
                    counter[config["label_length"]] / local_total if local_total else None
                ),
                "Conventional_window": f"{config['conventional_low']}-{config['conventional_high']}",
                "Conventional_window_count": sum(
                    counter[x]
                    for x in range(config["conventional_low"], config["conventional_high"] + 1)
                ),
                **metrics,
            })
        species_metric_rows.append(row)

    print("[4/6] Species- and validation-block-balanced focal curves", file=sys.stderr, flush=True)
    group_curve_rows = []
    block_metric_rows = []
    sensitivity_rows = []
    curve_ci_rows = []
    bootstrap_mode_rows = []
    bootstrap_summary_rows = []
    for group_index, (group, config) in enumerate(FOCAL.items()):
        focal_species = [s for s in species_order if species_group[s] == group]
        grid = list(range(config["search_low"], config["search_high"] + 1))
        species_curves = {s: local_species_curves[s] for s in focal_species}
        blocks_curves, members = block_curves(species_curves, focal_species, blocks, grid)
        species_mean = average_curves(list(species_curves.values()), grid)
        block_mean = average_curves(list(blocks_curves.values()), grid)
        for length in grid:
            group_curve_rows.append({
                "Group": group,
                "Length_bp": length,
                "Species_balanced_fraction": species_mean[length],
                "Validation_block_balanced_fraction": block_mean[length],
                "Species_count": len(focal_species),
                "Validation_block_count": len(blocks_curves),
            })
        for block, curve in sorted(blocks_curves.items()):
            metrics = peak_metrics(
                curve, config["search_low"], config["search_high"], args.smooth_sigma
            )
            block_metric_rows.append({
                "Group": group,
                "Validation_block": block,
                "Member_species": ";".join(sorted(members[block])),
                "Member_species_count": len(members[block]),
                "Exact_mode_bp": first_mode(curve, grid),
                **metrics,
            })
        for sigma in sigmas:
            species_metrics = peak_metrics(
                species_mean, config["search_low"], config["search_high"], sigma
            )
            block_metrics = peak_metrics(
                block_mean, config["search_low"], config["search_high"], sigma
            )
            for weighting, metrics in (
                ("SPECIES_BALANCED", species_metrics),
                ("VALIDATION_BLOCK_BALANCED", block_metrics),
            ):
                sensitivity_rows.append({
                    "Group": group,
                    "Weighting": weighting,
                    "Smoothing_sigma_bp": sigma,
                    **metrics,
                })
        ci, mode_dist, summary = bootstrap_blocks(
            group,
            blocks_curves,
            config,
            args.smooth_sigma,
            args.bootstrap,
            args.seed + group_index,
        )
        curve_ci_rows.extend(ci)
        bootstrap_mode_rows.extend(mode_dist)
        bootstrap_summary_rows.extend(summary)

    print("[5/6] Writing output and QC tables", file=sys.stderr, flush=True)
    write_tsv(
        args.out_prefix + "_species_length_frequency.tsv",
        frequency_rows,
        ["Species", "Group", "Validation_block", "Length_bp", "Intron_count", "Genome_fraction", "Global_range_fraction", "Total_valid_introns", "Introns_in_global_range"],
    )
    species_fields = [
        "Species", "Group", "Validation_block", "Total_valid_introns",
        "Introns_in_global_range", "Global_exact_mode_20_120_bp", "Focal_analysis",
        "Search_window", "Introns_in_search_window", "Exact_mode_in_search_window_bp",
        "Label_length_bp", "Label_length_count", "Label_length_local_fraction",
        "Conventional_window", "Conventional_window_count", "Smooth_mode_bp",
        "Smooth_mode_fraction", "Linear_baseline_at_mode", "Peak_prominence_ratio",
        "Peak_excess_fraction", "Residual_FWHM_bp", "Residual_halfmax_low",
        "Residual_halfmax_high",
    ]
    write_tsv(args.out_prefix + "_species_peak_metrics.tsv", species_metric_rows, species_fields)
    species_mode_counts = Counter()
    focal_species_totals = Counter()
    for row in species_metric_rows:
        if row["Focal_analysis"] != "YES":
            continue
        group = row["Group"]
        focal_species_totals[group] += 1
        for mode_type, column in (
            ("EXACT_MODE", "Exact_mode_in_search_window_bp"),
            ("SMOOTH_MODE", "Smooth_mode_bp"),
        ):
            mode = row.get(column)
            if mode is not None:
                species_mode_counts[(group, mode_type, mode)] += 1
    mode_count_rows = [
        {
            "Group": group,
            "Mode_type": mode_type,
            "Mode_length_bp": mode,
            "Species_count": count,
            "Fraction_of_focal_species": count / focal_species_totals[group],
            "Focal_species_total": focal_species_totals[group],
        }
        for (group, mode_type, mode), count in sorted(species_mode_counts.items())
    ]
    write_tsv(
        args.out_prefix + "_species_mode_counts.tsv",
        mode_count_rows,
        ["Group", "Mode_type", "Mode_length_bp", "Species_count", "Fraction_of_focal_species", "Focal_species_total"],
    )
    write_tsv(
        args.out_prefix + "_focal_group_balanced_curve.tsv",
        group_curve_rows,
        ["Group", "Length_bp", "Species_balanced_fraction", "Validation_block_balanced_fraction", "Species_count", "Validation_block_count"],
    )
    block_fields = [
        "Group", "Validation_block", "Member_species", "Member_species_count",
        "Exact_mode_bp", "Smooth_mode_bp", "Smooth_mode_fraction",
        "Linear_baseline_at_mode", "Peak_prominence_ratio", "Peak_excess_fraction",
        "Residual_FWHM_bp", "Residual_halfmax_low", "Residual_halfmax_high",
    ]
    write_tsv(args.out_prefix + "_focal_block_peak_metrics.tsv", block_metric_rows, block_fields)
    sensitivity_fields = [
        "Group", "Weighting", "Smoothing_sigma_bp", "Smooth_mode_bp",
        "Smooth_mode_fraction", "Linear_baseline_at_mode", "Peak_prominence_ratio",
        "Peak_excess_fraction", "Residual_FWHM_bp", "Residual_halfmax_low",
        "Residual_halfmax_high",
    ]
    write_tsv(args.out_prefix + "_smoothing_sensitivity.tsv", sensitivity_rows, sensitivity_fields)
    write_tsv(
        args.out_prefix + "_block_bootstrap_curve_ci.tsv",
        curve_ci_rows,
        ["Group", "Length_bp", "Bootstrap_mean_block_balanced_fraction", "Bootstrap_CI95_low", "Bootstrap_CI95_high", "Bootstrap_replicates"],
    )
    write_tsv(
        args.out_prefix + "_block_bootstrap_mode_distribution.tsv",
        bootstrap_mode_rows,
        ["Group", "Smooth_mode_bp", "Bootstrap_count", "Bootstrap_probability"],
    )
    bootstrap_fields = [
        "Group", "Validation_blocks", "Bootstrap_replicates", "Mode_median_bp",
        "Mode_CI95_low_bp", "Mode_CI95_high_bp", "Probability_mode_equals_label_length",
        "Probability_mode_within_conventional_window", "FWHM_median_bp",
        "FWHM_CI95_low_bp", "FWHM_CI95_high_bp", "Prominence_ratio_median",
        "Prominence_ratio_CI95_low", "Prominence_ratio_CI95_high",
    ]
    write_tsv(args.out_prefix + "_block_bootstrap_summary.tsv", bootstrap_summary_rows, bootstrap_fields)

    table_group_conflicts = sum(
        1 for species, values in table_groups.items()
        if len(values) != 1
    )
    missing_species = [species for species in species_order if totals[species] == 0]
    focal_missing_blocks = [
        species for species in species_order
        if species_group[species] in FOCAL and species not in explicitly_mapped
    ]
    focal_group_mismatches = []
    for species in species_order:
        if species_group[species] not in FOCAL:
            continue
        observed = table_groups.get(species, set())
        if observed != {species_group[species]}:
            focal_group_mismatches.append(species)
    failures = []
    if len(species_order) != args.expected_species:
        failures.append("unexpected_species_count")
    if sum(species_group[s] == "Cestoda" for s in species_order) != args.expected_cestoda:
        failures.append("unexpected_cestoda_count")
    if sum(species_group[s] == "Trematoda" for s in species_order) != args.expected_trematoda:
        failures.append("unexpected_trematoda_count")
    if missing_species:
        failures.append("species_without_valid_introns")
    if table_group_conflicts:
        failures.append("within_species_table_group_conflicts")
    if focal_missing_blocks:
        failures.append("focal_species_without_validation_block")
    if focal_group_mismatches:
        failures.append("focal_table_metadata_group_mismatch")
    if any(
        sum(1 for species in species_order if species_group[species] == group) == 0
        for group in FOCAL
    ):
        failures.append("missing_focal_group")

    parameters = [
        {"Parameter": "Intron_detail", "Value": args.intron_detail},
        {"Parameter": "Species_metadata", "Value": args.species_meta},
        {"Parameter": "Validation_blocks", "Value": args.validation_blocks},
        {"Parameter": "Global_frequency_range", "Value": f"{args.global_low}-{args.global_high} bp"},
        {"Parameter": "Cestoda_peak_search_window", "Value": "60-90 bp"},
        {"Parameter": "Trematoda_peak_search_window", "Value": "25-45 bp"},
        {"Parameter": "Primary_smoothing_sigma", "Value": args.smooth_sigma},
        {"Parameter": "Sensitivity_sigmas", "Value": ",".join(str(x) for x in sigmas)},
        {"Parameter": "Bootstrap_unit", "Value": "Validation_block"},
        {"Parameter": "Bootstrap_replicates", "Value": args.bootstrap},
        {"Parameter": "Random_seed", "Value": args.seed},
        {"Parameter": "Expected_species", "Value": args.expected_species},
        {"Parameter": "Expected_Cestoda", "Value": args.expected_cestoda},
        {"Parameter": "Expected_Trematoda", "Value": args.expected_trematoda},
        {"Parameter": "Frequency_denominator", "Value": "All valid introns within species; local curves separately normalized within the focal search window"},
    ]
    write_tsv(args.out_prefix + "_analysis_parameters.tsv", parameters, ["Parameter", "Value"])

    qc = [
        {"Metric": "Input_rows", "Value": input_rows},
        {"Metric": "Species_in_metadata", "Value": len(species_order)},
        {"Metric": "Species_with_valid_introns", "Value": sum(totals[s] > 0 for s in species_order)},
        {"Metric": "Total_valid_introns", "Value": sum(totals.values())},
        {"Metric": "Invalid_or_nonpositive_length_rows", "Value": sum(invalid.values())},
        {"Metric": "Cestoda_species", "Value": sum(species_group[s] == "Cestoda" for s in species_order)},
        {"Metric": "Trematoda_species", "Value": sum(species_group[s] == "Trematoda" for s in species_order)},
        {"Metric": "Focal_species_without_validation_block", "Value": len(focal_missing_blocks)},
        {"Metric": "Focal_table_metadata_group_mismatch_species", "Value": ";".join(focal_group_mismatches) if focal_group_mismatches else "NONE"},
        {"Metric": "Within_species_table_group_conflicts", "Value": table_group_conflicts},
        {"Metric": "Species_without_valid_introns", "Value": ";".join(missing_species) if missing_species else "NONE"},
        {"Metric": "QC_failures", "Value": ";".join(failures) if failures else "NONE"},
        {"Metric": "Run_status", "Value": "PASS" if not failures else "REVIEW_REQUIRED"},
    ]
    write_tsv(args.out_prefix + "_run_qc.tsv", qc, ["Metric", "Value"])

    print("[6/6] Complete", file=sys.stderr, flush=True)
    for row in qc:
        print(f"{row['Metric']}\t{row['Value']}", file=sys.stderr)
    if failures:
        raise RuntimeError("Genome-wide peak-center analysis requires review: " + "; ".join(failures))


if __name__ == "__main__":
    main()
