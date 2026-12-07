#!/usr/bin/env python3
"""Bootstrap confidence intervals for source-specific entries into 73 bp.

Two complementary nonparametric resampling schemes are implemented:

1. SITE_MULTINOMIAL resamples focal homologous sites with replacement.
2. ORTHOGROUP_CLUSTER resamples whole Orthogroups with replacement, retaining
   all focal sites within a selected Orthogroup.

Both analyses condition on the fitted F3 model and its posterior mapping.
They quantify sampling uncertainty across sites/Orthogroups, not CTMC
parameter, topology, branch-length, or annotation uncertainty.
"""

import argparse
import csv
import math
import os
import sys
import time


SOURCES = ("A", "S", "34", "M", "L")
PRIMARY_SCOPE = "FOCAL_EXACT_73_SITES"
CATEGORIES = (
    ("A", "SOURCE", ("A",)),
    ("S", "SOURCE", ("S",)),
    ("34", "SOURCE", ("34",)),
    ("M", "SOURCE", ("M",)),
    ("L", "SOURCE", ("L",)),
    ("M_PLUS_L_REMODELING", "COMBINED", ("M", "L")),
    ("NON34_REMODELING", "COMBINED", ("S", "M", "L")),
    ("ALL_PREEXISTING_REMODELING", "COMBINED", ("S", "34", "M", "L")),
)
CONTRASTS = (
    ("A_MINUS_NON34_REMODELING", {"A": 1, "S": -1, "M": -1, "L": -1}),
    ("A_MINUS_ALL_PREEXISTING_REMODELING",
     {"A": 1, "S": -1, "34": -1, "M": -1, "L": -1}),
    ("L_MINUS_M", {"L": 1, "M": -1}),
    ("M_PLUS_L_MINUS_34", {"M": 1, "L": 1, "34": -1}),
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Bootstrap source-contribution confidence intervals."
    )
    parser.add_argument("--pattern-expectations", required=True)
    parser.add_argument("--site-to-pattern", required=True)
    parser.add_argument("--source-summary", required=True)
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
    if args.report_every < 0:
        parser.error("--report-every must be nonnegative")
    return args


def ensure_parent(path):
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def read_tsv(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise RuntimeError("Empty TSV: {}".format(path))
        return reader.fieldnames, list(reader)


def require_columns(path, fields, required):
    missing = [field for field in required if field not in fields]
    if missing:
        raise RuntimeError("Missing columns in {}: {}".format(
            path, ",".join(missing)))


def write_tsv(path, fields, rows):
    ensure_parent(path)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def fmt(value):
    return "{:.12g}".format(float(value))


def load_pattern_expectations(path, np):
    event_fields = ["Expected_{}_to_73_events_per_site".format(x) for x in SOURCES]
    endpoint_fields = [
        "Expected_{}_to_73_endpoint_changes_per_site".format(x) for x in SOURCES
    ]
    required = [
        "Pattern_ID", "Weight", "Focal_group_exact_73_observed"
    ] + event_fields + endpoint_fields
    pattern_ids = []
    weights = []
    focal = []
    events = []
    endpoints = []
    seen = set()
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise RuntimeError("Empty TSV: {}".format(path))
        require_columns(path, reader.fieldnames, required)
        for line_number, row in enumerate(reader, 2):
            pattern_id = row["Pattern_ID"].strip()
            if not pattern_id or pattern_id in seen:
                raise RuntimeError("Blank or duplicate Pattern_ID at line {}".format(
                    line_number))
            seen.add(pattern_id)
            try:
                weight = int(row["Weight"])
                event_values = [float(row[field]) for field in event_fields]
                endpoint_values = [float(row[field]) for field in endpoint_fields]
            except ValueError:
                raise RuntimeError("Invalid numeric value at line {}".format(line_number))
            if weight <= 0:
                raise RuntimeError("Non-positive pattern weight at line {}".format(
                    line_number))
            if any(not math.isfinite(x) or x < 0
                   for x in event_values + endpoint_values):
                raise RuntimeError("Invalid posterior expectation at line {}".format(
                    line_number))
            flag = row["Focal_group_exact_73_observed"].strip().upper()
            if flag not in {"YES", "NO"}:
                raise RuntimeError("Invalid focal flag at line {}".format(line_number))
            pattern_ids.append(pattern_id)
            weights.append(weight)
            focal.append(flag == "YES")
            events.append(event_values)
            endpoints.append(endpoint_values)
    if not pattern_ids:
        raise RuntimeError("No pattern expectations loaded")
    return (
        pattern_ids,
        np.asarray(weights, dtype=np.int64),
        np.asarray(focal, dtype=bool),
        np.asarray(events, dtype=float),
        np.asarray(endpoints, dtype=float),
    )


def load_reference_summary(path, np):
    fields, rows = read_tsv(path)
    require_columns(path, fields, [
        "Scope", "Source_state", "Posterior_expected_events",
        "Event_contribution_fraction", "Posterior_expected_endpoint_changes",
        "Endpoint_contribution_fraction",
    ])
    selected = {}
    for row in rows:
        if row["Scope"].strip().upper() != PRIMARY_SCOPE:
            continue
        source = row["Source_state"].strip()
        if source not in SOURCES or source in selected:
            raise RuntimeError("Unexpected or duplicate focal source-summary row")
        selected[source] = row
    if set(selected) != set(SOURCES):
        raise RuntimeError("Source summary lacks the five focal source rows")
    events = np.asarray([
        float(selected[source]["Posterior_expected_events"]) for source in SOURCES
    ], dtype=float)
    endpoints = np.asarray([
        float(selected[source]["Posterior_expected_endpoint_changes"])
        for source in SOURCES
    ], dtype=float)
    event_fraction = np.asarray([
        float(selected[source]["Event_contribution_fraction"]) for source in SOURCES
    ], dtype=float)
    endpoint_fraction = np.asarray([
        float(selected[source]["Endpoint_contribution_fraction"]) for source in SOURCES
    ], dtype=float)
    return events, endpoints, event_fraction, endpoint_fraction


def build_cluster_units(
        path, pattern_lookup, focal, events, endpoints, weights, np):
    map_counts = np.zeros(len(weights), dtype=np.int64)
    clusters = {}
    focal_site_count = 0
    total_rows = 0
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise RuntimeError("Empty TSV: {}".format(path))
        require_columns(
            path, reader.fieldnames,
            ["Homologous_site_ID", "Orthogroup", "Pattern_ID"],
        )
        for line_number, row in enumerate(reader, 2):
            total_rows += 1
            pattern_id = row["Pattern_ID"].strip()
            if pattern_id not in pattern_lookup:
                raise RuntimeError("Unknown Pattern_ID at site-map line {}".format(
                    line_number))
            index = pattern_lookup[pattern_id]
            map_counts[index] += 1
            if not focal[index]:
                continue
            orthogroup = row["Orthogroup"].strip()
            site_id = row["Homologous_site_ID"].strip()
            if not orthogroup or not site_id:
                raise RuntimeError("Blank Orthogroup/site ID at line {}".format(
                    line_number))
            if orthogroup not in clusters:
                clusters[orthogroup] = np.zeros(2 * len(SOURCES), dtype=float)
            clusters[orthogroup][:len(SOURCES)] += events[index]
            clusters[orthogroup][len(SOURCES):] += endpoints[index]
            focal_site_count += 1
    if not np.array_equal(map_counts, weights):
        difference = np.abs(map_counts - weights)
        bad = int(np.count_nonzero(difference))
        raise RuntimeError(
            "Site-map counts do not match pattern weights for {} patterns; max difference={}"
            .format(bad, int(difference.max())))
    if not clusters:
        raise RuntimeError("No focal Orthogroups found")
    names = sorted(clusters)
    matrix = np.vstack([clusters[name] for name in names])
    return names, matrix, focal_site_count, total_rows


def bootstrap_units(units, draws, probabilities, replicates, batch_size, rng,
                    report_every, scheme, np):
    event_results = np.empty((replicates, len(SOURCES)), dtype=float)
    endpoint_results = np.empty((replicates, len(SOURCES)), dtype=float)
    completed = 0
    while completed < replicates:
        batch = min(batch_size, replicates - completed)
        counts = rng.multinomial(draws, probabilities, size=batch)
        totals = counts @ units
        event_totals = totals[:, :len(SOURCES)]
        endpoint_totals = totals[:, len(SOURCES):]
        event_denominator = event_totals.sum(axis=1)
        endpoint_denominator = endpoint_totals.sum(axis=1)
        if np.any(event_denominator <= 0) or np.any(endpoint_denominator <= 0):
            raise RuntimeError("Bootstrap replicate has a non-positive total")
        event_results[completed:completed + batch] = (
            event_totals / event_denominator[:, None]
        )
        endpoint_results[completed:completed + batch] = (
            endpoint_totals / endpoint_denominator[:, None]
        )
        completed += batch
        if report_every and (completed % report_every == 0 or completed == replicates):
            print("[{}] {:,}/{:,} replicates".format(
                scheme, completed, replicates), flush=True)
    return event_results, endpoint_results


def category_values(contributions, category_sources, source_index):
    indices = [source_index[source] for source in category_sources]
    return contributions[:, indices].sum(axis=1)


def summarize_bootstrap(scheme, metric, point, replicates, confidence_level,
                        np):
    alpha = 1.0 - confidence_level
    lower_q = 100.0 * alpha / 2.0
    upper_q = 100.0 * (1.0 - alpha / 2.0)
    source_index = {source: i for i, source in enumerate(SOURCES)}
    rows = []
    for category, category_type, members in CATEGORIES:
        point_value = sum(point[source_index[source]] for source in members)
        values = category_values(replicates, members, source_index)
        rows.append({
            "Scope": PRIMARY_SCOPE,
            "Resampling_scheme": scheme,
            "Metric": metric,
            "Category": category,
            "Category_type": category_type,
            "Member_sources": ",".join(members),
            "Point_estimate_fraction": fmt(point_value),
            "Point_estimate_percent": fmt(point_value * 100.0),
            "Bootstrap_mean_fraction": fmt(values.mean()),
            "Bootstrap_median_fraction": fmt(np.median(values)),
            "Bootstrap_standard_error": fmt(values.std(ddof=1)),
            "CI_level": fmt(confidence_level),
            "CI_lower_fraction": fmt(np.percentile(values, lower_q)),
            "CI_upper_fraction": fmt(np.percentile(values, upper_q)),
            "CI_lower_percent": fmt(np.percentile(values, lower_q) * 100.0),
            "CI_upper_percent": fmt(np.percentile(values, upper_q) * 100.0),
            "Replicates": len(values),
        })
    return rows


def summarize_contrasts(scheme, metric, point, replicates, confidence_level, np):
    alpha = 1.0 - confidence_level
    lower_q = 100.0 * alpha / 2.0
    upper_q = 100.0 * (1.0 - alpha / 2.0)
    source_index = {source: i for i, source in enumerate(SOURCES)}
    rows = []
    for contrast, coefficients in CONTRASTS:
        point_value = sum(
            coefficient * point[source_index[source]]
            for source, coefficient in coefficients.items()
        )
        values = np.zeros(len(replicates), dtype=float)
        for source, coefficient in coefficients.items():
            values += coefficient * replicates[:, source_index[source]]
        rows.append({
            "Scope": PRIMARY_SCOPE,
            "Resampling_scheme": scheme,
            "Metric": metric,
            "Contrast": contrast,
            "Point_difference_fraction": fmt(point_value),
            "Point_difference_percentage_points": fmt(point_value * 100.0),
            "Bootstrap_mean_difference": fmt(values.mean()),
            "Bootstrap_standard_error": fmt(values.std(ddof=1)),
            "CI_level": fmt(confidence_level),
            "CI_lower_fraction": fmt(np.percentile(values, lower_q)),
            "CI_upper_fraction": fmt(np.percentile(values, upper_q)),
            "CI_lower_percentage_points": fmt(np.percentile(values, lower_q) * 100.0),
            "CI_upper_percentage_points": fmt(np.percentile(values, upper_q) * 100.0),
            "Bootstrap_probability_gt_zero": fmt(np.mean(values > 0)),
            "Replicates": len(values),
        })
    return rows


def main():
    args = parse_args()
    started = time.time()
    try:
        import numpy as np
    except ImportError as exc:
        raise RuntimeError("NumPy is required: {}".format(exc))

    (pattern_ids, weights, focal, events, endpoints) = load_pattern_expectations(
        args.pattern_expectations, np
    )
    pattern_lookup = {pattern_id: i for i, pattern_id in enumerate(pattern_ids)}
    reference = load_reference_summary(args.source_summary, np)
    ref_events, ref_endpoints, ref_event_fraction, ref_endpoint_fraction = reference
    focal_weights = weights[focal]
    focal_events = events[focal]
    focal_endpoints = endpoints[focal]
    focal_site_count = int(focal_weights.sum())
    focal_pattern_count = int(focal.sum())
    if focal_site_count <= 0:
        raise RuntimeError("No focal exact-73 sites")
    point_events = focal_weights @ focal_events
    point_endpoints = focal_weights @ focal_endpoints
    point_event_fraction = point_events / point_events.sum()
    point_endpoint_fraction = point_endpoints / point_endpoints.sum()

    event_reference_error = float(np.max(np.abs(point_events - ref_events)))
    endpoint_reference_error = float(np.max(np.abs(point_endpoints - ref_endpoints)))
    event_fraction_error = float(np.max(np.abs(
        point_event_fraction - ref_event_fraction)))
    endpoint_fraction_error = float(np.max(np.abs(
        point_endpoint_fraction - ref_endpoint_fraction)))
    if event_reference_error > max(1e-6, float(ref_events.sum()) * 1e-10):
        raise RuntimeError("Pattern event totals do not match source summary")
    if endpoint_reference_error > max(1e-6, float(ref_endpoints.sum()) * 1e-10):
        raise RuntimeError("Pattern endpoint totals do not match source summary")

    cluster_names, cluster_units, mapped_focal_sites, mapped_total_sites = (
        build_cluster_units(
            args.site_to_pattern, pattern_lookup, focal, events, endpoints,
            weights, np
        )
    )
    if mapped_focal_sites != focal_site_count:
        raise RuntimeError("Focal site count differs between pattern and site-map files")
    cluster_events = cluster_units[:, :len(SOURCES)].sum(axis=0)
    cluster_endpoints = cluster_units[:, len(SOURCES):].sum(axis=0)
    cluster_event_error = float(np.max(np.abs(cluster_events - point_events)))
    cluster_endpoint_error = float(np.max(np.abs(cluster_endpoints - point_endpoints)))
    if cluster_event_error > max(1e-6, float(point_events.sum()) * 1e-10):
        raise RuntimeError("Orthogroup event aggregation failed to reconcile")
    if cluster_endpoint_error > max(1e-6, float(point_endpoints.sum()) * 1e-10):
        raise RuntimeError("Orthogroup endpoint aggregation failed to reconcile")

    focal_units = np.hstack([focal_events, focal_endpoints])
    site_probabilities = focal_weights.astype(float) / focal_site_count
    cluster_count = len(cluster_names)
    cluster_probabilities = np.full(cluster_count, 1.0 / cluster_count, dtype=float)
    rng = np.random.default_rng(args.random_seed)
    results = {}
    results["SITE_MULTINOMIAL"] = bootstrap_units(
        focal_units, focal_site_count, site_probabilities,
        args.replicates, args.batch_size, rng, args.report_every,
        "SITE_MULTINOMIAL", np,
    )
    results["ORTHOGROUP_CLUSTER"] = bootstrap_units(
        cluster_units, cluster_count, cluster_probabilities,
        args.replicates, args.batch_size, rng, args.report_every,
        "ORTHOGROUP_CLUSTER", np,
    )

    ci_rows = []
    contrast_rows = []
    replicate_rows = []
    source_index = {source: i for i, source in enumerate(SOURCES)}
    for scheme, (event_reps, endpoint_reps) in results.items():
        for metric, point, reps in (
            ("EVENT_CONTRIBUTION", point_event_fraction, event_reps),
            ("ENDPOINT_CONTRIBUTION", point_endpoint_fraction, endpoint_reps),
        ):
            ci_rows.extend(summarize_bootstrap(
                scheme, metric, point, reps, args.confidence_level, np
            ))
            contrast_rows.extend(summarize_contrasts(
                scheme, metric, point, reps, args.confidence_level, np
            ))
        for replicate in range(args.replicates):
            row = {
                "Scope": PRIMARY_SCOPE,
                "Resampling_scheme": scheme,
                "Replicate": replicate + 1,
            }
            for source in SOURCES:
                index = source_index[source]
                row["Event_fraction_{}".format(source)] = fmt(event_reps[replicate, index])
                row["Endpoint_fraction_{}".format(source)] = fmt(
                    endpoint_reps[replicate, index])
            row["Event_fraction_M_plus_L"] = fmt(
                event_reps[replicate, source_index["M"]] +
                event_reps[replicate, source_index["L"]])
            row["Event_fraction_non34_remodeling"] = fmt(
                event_reps[replicate, source_index["S"]] +
                event_reps[replicate, source_index["M"]] +
                event_reps[replicate, source_index["L"]])
            replicate_rows.append(row)

    write_tsv(
        args.out_prefix + "_ci_summary.tsv", list(ci_rows[0]), ci_rows
    )
    write_tsv(
        args.out_prefix + "_contrast_summary.tsv",
        list(contrast_rows[0]), contrast_rows,
    )
    write_tsv(
        args.out_prefix + "_bootstrap_replicates.tsv",
        list(replicate_rows[0]), replicate_rows,
    )
    elapsed = time.time() - started
    contribution_sum_error = max(
        float(np.max(np.abs(reps.sum(axis=1) - 1.0)))
        for pair in results.values() for reps in pair
    )
    qc_rows = [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "Scope", "Value": PRIMARY_SCOPE},
        {"Metric": "Pattern_expectations_file", "Value": os.path.abspath(args.pattern_expectations)},
        {"Metric": "Site_to_pattern_file", "Value": os.path.abspath(args.site_to_pattern)},
        {"Metric": "Source_summary_file", "Value": os.path.abspath(args.source_summary)},
        {"Metric": "Sources", "Value": ",".join(SOURCES)},
        {"Metric": "Patterns_total", "Value": len(pattern_ids)},
        {"Metric": "Patterns_in_scope", "Value": focal_pattern_count},
        {"Metric": "Sites_total", "Value": int(weights.sum())},
        {"Metric": "Sites_in_scope", "Value": focal_site_count},
        {"Metric": "Site_map_rows", "Value": mapped_total_sites},
        {"Metric": "Orthogroups_in_scope", "Value": cluster_count},
        {"Metric": "Replicates_per_scheme", "Value": args.replicates},
        {"Metric": "Random_seed", "Value": args.random_seed},
        {"Metric": "Confidence_level", "Value": fmt(args.confidence_level)},
        {"Metric": "Resampling_schemes", "Value": "SITE_MULTINOMIAL,ORTHOGROUP_CLUSTER"},
        {"Metric": "Pattern_vs_source_event_max_abs_error", "Value": fmt(event_reference_error)},
        {"Metric": "Pattern_vs_source_endpoint_max_abs_error", "Value": fmt(endpoint_reference_error)},
        {"Metric": "Pattern_vs_source_event_fraction_max_abs_error", "Value": fmt(event_fraction_error)},
        {"Metric": "Pattern_vs_source_endpoint_fraction_max_abs_error", "Value": fmt(endpoint_fraction_error)},
        {"Metric": "Orthogroup_vs_pattern_event_max_abs_error", "Value": fmt(cluster_event_error)},
        {"Metric": "Orthogroup_vs_pattern_endpoint_max_abs_error", "Value": fmt(cluster_endpoint_error)},
        {"Metric": "Bootstrap_contribution_sum_max_abs_error", "Value": fmt(contribution_sum_error)},
        {"Metric": "Elapsed_seconds", "Value": fmt(elapsed)},
    ]
    write_tsv(args.out_prefix + "_run_qc.tsv", ["Metric", "Value"], qc_rows)
    parameter_rows = [
        {"Parameter": "Primary_inference", "Value": "ORTHOGROUP_CLUSTER percentile confidence interval"},
        {"Parameter": "Sensitivity_inference", "Value": "SITE_MULTINOMIAL percentile confidence interval"},
        {"Parameter": "Site_scheme", "Value": "multinomial resampling of focal homologous sites using pattern weights"},
        {"Parameter": "Cluster_scheme", "Value": "multinomial resampling of Orthogroups with all focal sites retained within each sampled cluster"},
        {"Parameter": "Uncertainty_captured", "Value": "sampling variation among focal sites and Orthogroups conditional on fitted F3 posterior mappings"},
        {"Parameter": "Uncertainty_not_captured", "Value": "CTMC parameter, tree topology, branch length, state-threshold, and annotation uncertainty"},
        {"Parameter": "CI_method", "Value": "two-sided percentile bootstrap"},
    ]
    write_tsv(
        args.out_prefix + "_analysis_parameters.tsv",
        ["Parameter", "Value"], parameter_rows,
    )
    print(
        "PASS: {} focal sites in {} Orthogroups; {:,} replicates for each of "
        "two schemes; elapsed {:.1f}s.".format(
            focal_site_count, cluster_count, args.replicates, elapsed
        ),
        flush=True,
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write("ERROR: {}\n".format(exc))
        sys.exit(1)
