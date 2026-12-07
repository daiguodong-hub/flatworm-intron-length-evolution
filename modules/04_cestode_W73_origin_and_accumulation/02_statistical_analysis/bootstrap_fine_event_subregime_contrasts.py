#!/usr/bin/env python3
"""Bootstrap Cestoda stem-versus-crown source contributions into 73 bp.

The analysis conditions on fitted F3 posterior mappings. It resamples either
focal homologous sites or whole Orthogroups, then recomputes source fractions
within the Cestoda stem and crown. The key interaction is the crown-minus-stem
change in A-versus-pre-existing-remodeling balance.
"""

import argparse
import csv
import math
import os
import sys
import time


SOURCES = ("A", "S", "34", "M", "L")
REGIMES = ("CESTODA_STEM", "CESTODA_CROWN")
SCOPE = "FOCAL_EXACT_73_SITES"
CATEGORIES = (
    ("A", ("A",)),
    ("S", ("S",)),
    ("34", ("34",)),
    ("M", ("M",)),
    ("L", ("L",)),
    ("M_PLUS_L_REMODELING", ("M", "L")),
    ("ALL_PREEXISTING_REMODELING", ("S", "34", "M", "L")),
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Bootstrap Cestoda stem/crown source-composition contrasts."
    )
    parser.add_argument("--pattern-subregime-expectations", required=True)
    parser.add_argument("--site-to-pattern", required=True)
    parser.add_argument("--subregime-summary", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--replicates", type=int, default=2000)
    parser.add_argument("--batch-size", type=int, default=50)
    parser.add_argument("--random-seed", type=int, default=20260827)
    parser.add_argument("--confidence-level", type=float, default=0.95)
    parser.add_argument("--report-every", type=int, default=250)
    args = parser.parse_args()
    if args.replicates < 100:
        parser.error("--replicates must be at least 100")
    if args.batch_size <= 0:
        parser.error("--batch-size must be positive")
    if not 0.5 < args.confidence_level < 1.0:
        parser.error("--confidence-level must be between 0.5 and 1")
    return args


def fmt(value):
    return "{:.12g}".format(float(value))


def ensure_parent(path):
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def write_tsv(path, fields, rows):
    ensure_parent(path)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def require_columns(path, fields, required):
    missing = [field for field in required if field not in fields]
    if missing:
        raise RuntimeError(
            "Missing columns in {}: {}".format(path, ",".join(missing))
        )


def load_pattern_table(path, np):
    event_fields = [
        "Expected_{}_to_73_events_per_site".format(x) for x in SOURCES
    ]
    endpoint_fields = [
        "Expected_{}_to_73_endpoint_changes_per_site".format(x)
        for x in SOURCES
    ]
    required = [
        "Pattern_ID", "Weight", "Focal_group_exact_73_observed", "Regime_5"
    ] + event_fields + endpoint_fields

    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        row_count = sum(1 for _ in handle) - 1
    if row_count <= 0 or row_count % len(REGIMES):
        raise RuntimeError("Unexpected subregime pattern-table row count")
    pattern_count = row_count // len(REGIMES)
    events = np.empty((pattern_count, len(REGIMES), len(SOURCES)), dtype=float)
    endpoints = np.empty_like(events)
    weights = np.empty(pattern_count, dtype=np.int64)
    focal = np.empty(pattern_count, dtype=bool)
    filled = np.zeros((pattern_count, len(REGIMES)), dtype=bool)
    pattern_ids = []
    lookup = {}
    regime_index = {name: i for i, name in enumerate(REGIMES)}

    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(path, reader.fieldnames or [], required)
        for line_number, row in enumerate(reader, 2):
            pattern_id = row["Pattern_ID"].strip()
            regime = row["Regime_5"].strip().upper()
            if not pattern_id or regime not in regime_index:
                raise RuntimeError("Invalid pattern/regime at line {}".format(line_number))
            if pattern_id not in lookup:
                index = len(pattern_ids)
                if index >= pattern_count:
                    raise RuntimeError("Too many unique patterns")
                lookup[pattern_id] = index
                pattern_ids.append(pattern_id)
                try:
                    weights[index] = int(row["Weight"])
                except ValueError:
                    raise RuntimeError("Invalid weight at line {}".format(line_number))
                flag = row["Focal_group_exact_73_observed"].strip().upper()
                if flag not in {"YES", "NO"}:
                    raise RuntimeError("Invalid focal flag at line {}".format(line_number))
                focal[index] = flag == "YES"
            index = lookup[pattern_id]
            rindex = regime_index[regime]
            if filled[index, rindex]:
                raise RuntimeError(
                    "Duplicate pattern/regime at line {}".format(line_number)
                )
            if int(row["Weight"]) != weights[index]:
                raise RuntimeError("Inconsistent pattern weight at line {}".format(line_number))
            if (row["Focal_group_exact_73_observed"].strip().upper() == "YES") != focal[index]:
                raise RuntimeError("Inconsistent focal flag at line {}".format(line_number))
            try:
                events[index, rindex] = [float(row[x]) for x in event_fields]
                endpoints[index, rindex] = [float(row[x]) for x in endpoint_fields]
            except ValueError:
                raise RuntimeError("Non-numeric expectation at line {}".format(line_number))
            filled[index, rindex] = True

    if len(pattern_ids) != pattern_count or not filled.all():
        raise RuntimeError("Incomplete pattern-by-subregime table")
    if np.any(~np.isfinite(events)) or np.any(~np.isfinite(endpoints)):
        raise RuntimeError("Non-finite posterior expectation")
    if events.min() < -1e-10 or endpoints.min() < -1e-10:
        raise RuntimeError("Negative posterior expectation")
    return pattern_ids, lookup, weights, focal, events, endpoints


def load_reference(path, np):
    event = np.zeros((len(REGIMES), len(SOURCES)), dtype=float)
    endpoint = np.zeros_like(event)
    seen = set()
    regime_index = {name: i for i, name in enumerate(REGIMES)}
    source_index = {name: i for i, name in enumerate(SOURCES)}
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(path, reader.fieldnames or [], [
            "Scope", "Regime_5", "Source_state",
            "Posterior_expected_events", "Posterior_expected_endpoint_changes",
        ])
        for row in reader:
            if row["Scope"].strip().upper() != SCOPE:
                continue
            regime = row["Regime_5"].strip().upper()
            source = row["Source_state"].strip()
            if regime not in regime_index or source not in source_index:
                continue
            key = (regime, source)
            if key in seen:
                raise RuntimeError("Duplicate reference row {}:{}".format(*key))
            seen.add(key)
            event[regime_index[regime], source_index[source]] = float(
                row["Posterior_expected_events"])
            endpoint[regime_index[regime], source_index[source]] = float(
                row["Posterior_expected_endpoint_changes"])
    expected = {(r, s) for r in REGIMES for s in SOURCES}
    if seen != expected:
        raise RuntimeError("Incomplete focal subregime reference summary")
    return event, endpoint


def build_clusters(path, lookup, weights, focal, units, np):
    counts = np.zeros(len(weights), dtype=np.int64)
    clusters = {}
    focal_sites = 0
    rows = 0
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(path, reader.fieldnames or [], [
            "Homologous_site_ID", "Orthogroup", "Pattern_ID"
        ])
        for line_number, row in enumerate(reader, 2):
            rows += 1
            pattern_id = row["Pattern_ID"].strip()
            if pattern_id not in lookup:
                raise RuntimeError("Unknown pattern at site-map line {}".format(line_number))
            index = lookup[pattern_id]
            counts[index] += 1
            if not focal[index]:
                continue
            orthogroup = row["Orthogroup"].strip()
            site_id = row["Homologous_site_ID"].strip()
            if not orthogroup or not site_id:
                raise RuntimeError("Blank focal site key at line {}".format(line_number))
            if orthogroup not in clusters:
                clusters[orthogroup] = np.zeros(units.shape[1], dtype=float)
            clusters[orthogroup] += units[index]
            focal_sites += 1
    if not np.array_equal(counts, weights):
        difference = np.abs(counts - weights)
        raise RuntimeError(
            "Site-map counts differ from pattern weights for {} patterns; max={}".format(
                int((difference != 0).sum()), int(difference.max()))
        )
    names = sorted(clusters)
    return names, np.vstack([clusters[x] for x in names]), focal_sites, rows


def fractions_from_totals(totals, np):
    # totals: batch x 20 = events(2x5), endpoints(2x5)
    batch = totals.shape[0]
    event = totals[:, :10].reshape(batch, 2, 5)
    endpoint = totals[:, 10:].reshape(batch, 2, 5)
    event_den = event.sum(axis=2)
    endpoint_den = endpoint.sum(axis=2)
    if np.any(event_den <= 0) or np.any(endpoint_den <= 0):
        raise RuntimeError("Bootstrap replicate has non-positive subregime total")
    return event / event_den[:, :, None], endpoint / endpoint_den[:, :, None]


def bootstrap_units(units, draws, probabilities, replicates, batch_size,
                    rng, report_every, label, np):
    event_result = np.empty((replicates, 2, 5), dtype=float)
    endpoint_result = np.empty_like(event_result)
    completed = 0
    while completed < replicates:
        batch = min(batch_size, replicates - completed)
        counts = rng.multinomial(draws, probabilities, size=batch)
        event_fraction, endpoint_fraction = fractions_from_totals(
            counts @ units, np
        )
        event_result[completed:completed + batch] = event_fraction
        endpoint_result[completed:completed + batch] = endpoint_fraction
        completed += batch
        if report_every and (completed % report_every == 0 or completed == replicates):
            print("[{}] {:,}/{:,} replicates".format(
                label, completed, replicates), flush=True)
    return event_result, endpoint_result


def percentile_interval(values, level, np):
    alpha = 1.0 - level
    return (
        float(np.percentile(values, 100.0 * alpha / 2.0)),
        float(np.percentile(values, 100.0 * (1.0 - alpha / 2.0))),
    )


def category_values(fractions, members):
    index = {name: i for i, name in enumerate(SOURCES)}
    return fractions[:, :, [index[x] for x in members]].sum(axis=2)


def point_fractions(event, endpoint, np):
    return (
        event / event.sum(axis=1, keepdims=True),
        endpoint / endpoint.sum(axis=1, keepdims=True),
    )


def contrast_values(fractions, np):
    idx = {name: i for i, name in enumerate(SOURCES)}
    stem = fractions[:, 0]
    crown = fractions[:, 1]
    stem_a = stem[:, idx["A"]]
    crown_a = crown[:, idx["A"]]
    stem_ml = stem[:, idx["M"]] + stem[:, idx["L"]]
    crown_ml = crown[:, idx["M"]] + crown[:, idx["L"]]
    stem_pre = 1.0 - stem_a
    crown_pre = 1.0 - crown_a
    return {
        "STEM_M_PLUS_L_MINUS_A": stem_ml - stem_a,
        "STEM_PREEXISTING_MINUS_A": stem_pre - stem_a,
        "CROWN_A_MINUS_M_PLUS_L": crown_a - crown_ml,
        "CROWN_A_MINUS_PREEXISTING": crown_a - crown_pre,
        "CROWN_MINUS_STEM_A_FRACTION": crown_a - stem_a,
        "CROWN_MINUS_STEM_PREEXISTING_FRACTION": crown_pre - stem_pre,
        "SHIFT_IN_A_VS_PREEXISTING_BALANCE":
            (crown_a - crown_pre) - (stem_a - stem_pre),
        "STEM_M_PLUS_L_MINUS_34": stem_ml - stem[:, idx["34"]],
        "CROWN_M_PLUS_L_MINUS_34": crown_ml - crown[:, idx["34"]],
    }


def main():
    args = parse_args()
    started = time.time()
    import numpy as np

    (pattern_ids, lookup, weights, focal, events, endpoints) = load_pattern_table(
        args.pattern_subregime_expectations, np
    )
    reference_event, reference_endpoint = load_reference(
        args.subregime_summary, np
    )
    focal_weights = weights[focal]
    focal_sites = int(focal_weights.sum())
    focal_events = events[focal]
    focal_endpoints = endpoints[focal]
    event_total = np.einsum("n,nrs->rs", focal_weights, focal_events)
    endpoint_total = np.einsum("n,nrs->rs", focal_weights, focal_endpoints)
    event_reference_error = float(np.max(np.abs(event_total - reference_event)))
    endpoint_reference_error = float(np.max(np.abs(
        endpoint_total - reference_endpoint)))
    if event_reference_error > max(1e-6, float(reference_event.sum()) * 1e-10):
        raise RuntimeError("Pattern/subregime event reference reconciliation failed")
    if endpoint_reference_error > max(
            1e-6, float(reference_endpoint.sum()) * 1e-10):
        raise RuntimeError("Pattern/subregime endpoint reference reconciliation failed")

    all_units = np.concatenate([
        events.reshape(len(pattern_ids), 10),
        endpoints.reshape(len(pattern_ids), 10),
    ], axis=1)
    cluster_names, cluster_units, mapped_focal_sites, mapped_rows = build_clusters(
        args.site_to_pattern, lookup, weights, focal, all_units, np
    )
    if mapped_focal_sites != focal_sites:
        raise RuntimeError("Focal site count differs between pattern and site map")
    focal_units = all_units[focal]
    cluster_total = cluster_units.sum(axis=0)
    pattern_total = np.concatenate([event_total.ravel(), endpoint_total.ravel()])
    cluster_error = float(np.max(np.abs(cluster_total - pattern_total)))
    if cluster_error > max(1e-6, float(pattern_total.sum()) * 1e-10):
        raise RuntimeError("Orthogroup/subregime aggregation failed")

    rng = np.random.default_rng(args.random_seed)
    results = {}
    results["SITE_MULTINOMIAL"] = bootstrap_units(
        focal_units, focal_sites, focal_weights.astype(float) / focal_sites,
        args.replicates, args.batch_size, rng, args.report_every,
        "SITE_MULTINOMIAL", np,
    )
    cluster_count = len(cluster_names)
    results["ORTHOGROUP_CLUSTER"] = bootstrap_units(
        cluster_units, cluster_count,
        np.full(cluster_count, 1.0 / cluster_count, dtype=float),
        args.replicates, args.batch_size, rng, args.report_every,
        "ORTHOGROUP_CLUSTER", np,
    )

    point_event, point_endpoint = point_fractions(
        event_total, endpoint_total, np
    )
    ci_rows = []
    contrast_rows = []
    replicate_rows = []
    regime_index = {name: i for i, name in enumerate(REGIMES)}
    for scheme, (event_reps, endpoint_reps) in results.items():
        for metric, point, reps in (
            ("EVENT_CONTRIBUTION", point_event, event_reps),
            ("ENDPOINT_CONTRIBUTION", point_endpoint, endpoint_reps),
        ):
            for category, members in CATEGORIES:
                values = category_values(reps, members)
                point_values = category_values(point[None, :, :], members)[0]
                for regime in REGIMES:
                    rindex = regime_index[regime]
                    lower, upper = percentile_interval(
                        values[:, rindex], args.confidence_level, np
                    )
                    ci_rows.append({
                        "Scope": SCOPE,
                        "Resampling_scheme": scheme,
                        "Metric": metric,
                        "Regime_5": regime,
                        "Category": category,
                        "Member_sources": ",".join(members),
                        "Point_estimate_fraction": fmt(point_values[rindex]),
                        "Point_estimate_percent": fmt(point_values[rindex] * 100),
                        "Bootstrap_mean_fraction": fmt(values[:, rindex].mean()),
                        "Bootstrap_standard_error": fmt(values[:, rindex].std(ddof=1)),
                        "CI_level": fmt(args.confidence_level),
                        "CI_lower_fraction": fmt(lower),
                        "CI_upper_fraction": fmt(upper),
                        "CI_lower_percent": fmt(lower * 100),
                        "CI_upper_percent": fmt(upper * 100),
                        "Replicates": args.replicates,
                    })
            point_contrasts = contrast_values(point[None, :, :], np)
            replicate_contrasts = contrast_values(reps, np)
            for name, values in replicate_contrasts.items():
                lower, upper = percentile_interval(
                    values, args.confidence_level, np
                )
                point_value = float(point_contrasts[name][0])
                contrast_rows.append({
                    "Scope": SCOPE,
                    "Resampling_scheme": scheme,
                    "Metric": metric,
                    "Contrast": name,
                    "Point_difference_fraction": fmt(point_value),
                    "Point_difference_percentage_points": fmt(point_value * 100),
                    "Bootstrap_mean_difference": fmt(values.mean()),
                    "Bootstrap_standard_error": fmt(values.std(ddof=1)),
                    "CI_level": fmt(args.confidence_level),
                    "CI_lower_fraction": fmt(lower),
                    "CI_upper_fraction": fmt(upper),
                    "CI_lower_percentage_points": fmt(lower * 100),
                    "CI_upper_percentage_points": fmt(upper * 100),
                    "Bootstrap_probability_gt_zero": fmt((values > 0).mean()),
                    "Replicates": args.replicates,
                })
            idx = {name: i for i, name in enumerate(SOURCES)}
            shift = replicate_contrasts["SHIFT_IN_A_VS_PREEXISTING_BALANCE"]
            for replicate in range(args.replicates):
                replicate_rows.append({
                    "Resampling_scheme": scheme,
                    "Metric": metric,
                    "Replicate": replicate + 1,
                    "Stem_A_fraction": fmt(reps[replicate, 0, idx["A"]]),
                    "Stem_M_plus_L_fraction": fmt(
                        reps[replicate, 0, idx["M"]] + reps[replicate, 0, idx["L"]]),
                    "Crown_A_fraction": fmt(reps[replicate, 1, idx["A"]]),
                    "Crown_M_plus_L_fraction": fmt(
                        reps[replicate, 1, idx["M"]] + reps[replicate, 1, idx["L"]]),
                    "Shift_A_vs_preexisting_balance": fmt(shift[replicate]),
                })

    write_tsv(args.out_prefix + "_subregime_ci_summary.tsv",
              list(ci_rows[0]), ci_rows)
    write_tsv(args.out_prefix + "_stem_crown_contrasts.tsv",
              list(contrast_rows[0]), contrast_rows)
    write_tsv(args.out_prefix + "_bootstrap_replicates.tsv",
              list(replicate_rows[0]), replicate_rows)

    fraction_sum_error = max(
        float(np.max(np.abs(reps.sum(axis=2) - 1.0)))
        for pair in results.values() for reps in pair
    )
    elapsed = time.time() - started
    qc_rows = [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "Scope", "Value": SCOPE},
        {"Metric": "Patterns_total", "Value": len(pattern_ids)},
        {"Metric": "Patterns_in_scope", "Value": int(focal.sum())},
        {"Metric": "Sites_total", "Value": int(weights.sum())},
        {"Metric": "Sites_in_scope", "Value": focal_sites},
        {"Metric": "Site_map_rows", "Value": mapped_rows},
        {"Metric": "Orthogroups_in_scope", "Value": cluster_count},
        {"Metric": "Subregimes", "Value": ",".join(REGIMES)},
        {"Metric": "Replicates_per_scheme", "Value": args.replicates},
        {"Metric": "Random_seed", "Value": args.random_seed},
        {"Metric": "Confidence_level", "Value": fmt(args.confidence_level)},
        {"Metric": "Pattern_vs_reference_event_max_abs_error",
         "Value": fmt(event_reference_error)},
        {"Metric": "Pattern_vs_reference_endpoint_max_abs_error",
         "Value": fmt(endpoint_reference_error)},
        {"Metric": "Orthogroup_vs_pattern_max_abs_error",
         "Value": fmt(cluster_error)},
        {"Metric": "Bootstrap_within_subregime_fraction_sum_max_abs_error",
         "Value": fmt(fraction_sum_error)},
        {"Metric": "Elapsed_seconds", "Value": fmt(elapsed)},
    ]
    write_tsv(args.out_prefix + "_run_qc.tsv", ["Metric", "Value"], qc_rows)
    parameter_rows = [
        {"Parameter": "Primary_inference",
         "Value": "ORTHOGROUP_CLUSTER percentile confidence interval"},
        {"Parameter": "Sensitivity_inference",
         "Value": "SITE_MULTINOMIAL percentile confidence interval"},
        {"Parameter": "Primary_interaction",
         "Value": "(A-pre-existing)_crown minus (A-pre-existing)_stem"},
        {"Parameter": "Fraction_denominator",
         "Value": "all expected entries into 73 within each subregime"},
        {"Parameter": "Uncertainty_captured",
         "Value": "sampling variation among focal sites and Orthogroups conditional on fitted F3 mappings"},
        {"Parameter": "Uncertainty_not_captured",
         "Value": "CTMC parameter, topology, branch length, threshold, and annotation uncertainty"},
    ]
    write_tsv(args.out_prefix + "_analysis_parameters.tsv",
              ["Parameter", "Value"], parameter_rows)
    print(
        "PASS: stem/crown bootstrap for {:,} focal sites in {:,} Orthogroups; "
        "{:,.0f}s elapsed.".format(focal_sites, cluster_count, elapsed),
        flush=True,
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write("ERROR: {}\n".format(exc))
        sys.exit(1)
