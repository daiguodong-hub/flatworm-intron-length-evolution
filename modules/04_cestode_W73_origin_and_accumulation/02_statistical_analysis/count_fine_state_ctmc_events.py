#!/usr/bin/env python3
"""Posterior expected CTMC entries into a broad peak-length state.

The fitted six-state F3 model supplies a regime-specific generator Q.  For
each branch and each observed tip pattern, this script uses inside/outside
tree messages to calculate posterior expected dwell time in every state.
The expected number of i->destination jumps uses the standard CTMC
jump-count integral

    integral P(a,i;s) q(i,destination) P(destination,b;t-s) ds,

inside the tree posterior.  Posterior dwell time is reported separately as a
measure of source-state opportunity; under conditioning on future tip data it
must not be multiplied by the raw rate to obtain jump counts.

This is an event-flux summary, not an exclusive assignment of each extant
observed peak-window intron to one ancestral source. Endpoint posterior
probabilities are also reported as a complementary, multiple-hit-insensitive
summary.
"""

import argparse
import csv
import math
import os
import sys
import time
from collections import defaultdict

import benchmark_fine_state_ctmc as fine
import fit_branch_regime_ctmc as core
import fit_fine_state_ctmc as fit


SOURCE_MEANINGS = {
    "A": "intron absent",
    "S": "present length <30 bp",
    "34": "present length 30-39 bp",
    "M": "present length 40-67 bp",
    "73": "present length 68-78 bp",
    "L": "present length >78 bp",
}


def destination_tip_code(state):
    """Map six-state model names to compressed tip-pattern symbols."""
    return {"34": "B", "73": "C"}[state]


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Count posterior expected source-specific CTMC events into the "
            "30-39 or 68-78 bp peak class on a focal lineage."
        )
    )
    parser.add_argument("--patterns", required=True)
    parser.add_argument("--tip-order", required=True)
    parser.add_argument("--branch-regimes", required=True)
    parser.add_argument("--parameter-estimates", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--model", default="F3")
    parser.add_argument("--target-regime", default="CESTODA")
    parser.add_argument("--focal-tip-group", default="Cestoda",
                        help="Tip-order Group used to define focal observed destination sites.")
    parser.add_argument("--destination-state", default="73")
    parser.add_argument("--chunk-size", type=int, default=2000)
    parser.add_argument("--max-patterns", type=int, default=None,
                        help="Testing only: use the first N compressed patterns.")
    parser.add_argument("--report-every-chunks", type=int, default=10)
    parser.add_argument("--no-pattern-table", action="store_true",
                        help="Do not write the pattern-level posterior table.")
    parser.add_argument(
        "--write-subregime-pattern-table", action="store_true",
        help=(
            "Write per-pattern source expectations separately for each "
            "Regime_5 category on target branches; used for stem/crown bootstrap."
        ),
    )
    args = parser.parse_args()
    args.model = args.model.strip().upper()
    args.target_regime = args.target_regime.strip().upper()
    if args.model != "F3":
        parser.error("This source-specific analysis currently requires --model F3")
    if args.target_regime not in {"BACKGROUND", "CESTODA", "TREMATODA"}:
        parser.error("Invalid --target-regime")
    if args.destination_state not in {"34", "73"}:
        parser.error("--destination-state must be 34 or 73")
    if args.chunk_size <= 0 or args.report_every_chunks < 0:
        parser.error("chunk-size must be positive and report-every-chunks nonnegative")
    if args.max_patterns is not None and args.max_patterns <= 0:
        parser.error("--max-patterns must be positive")
    return args


def load_theta(path, model, np):
    fields, rows = core.read_tsv(path)
    core.require_columns(path, fields, ["Model", "Parameter", "Estimate_log"])
    estimates = {}
    duplicate = set()
    for row in rows:
        if row["Model"].strip().upper() != model:
            continue
        if row.get("Parameter_type", "FREE").strip().upper() != "FREE":
            continue
        name = row["Parameter"].strip()
        if name in estimates:
            duplicate.add(name)
        try:
            value = float(row["Estimate_log"])
        except ValueError:
            raise RuntimeError("Non-numeric Estimate_log for {}".format(name))
        if not math.isfinite(value):
            raise RuntimeError("Non-finite Estimate_log for {}".format(name))
        estimates[name] = value
    if duplicate:
        raise RuntimeError("Duplicate model parameters: {}".format(
            ",".join(sorted(duplicate))))
    names = fit.parameter_names(model)
    missing = [name for name in names if name not in estimates]
    if missing:
        raise RuntimeError("Missing {} parameters: {}".format(model, ",".join(missing)))
    return np.asarray([estimates[name] for name in names], dtype=float), names


def load_edge_metadata(path):
    fields, rows = core.read_tsv(path)
    core.require_columns(path, fields, [
        "Edge_ID", "Parent_node", "Child_node", "Branch_length", "Regime_3"
    ])
    result = {}
    for row in rows:
        child = row["Child_node"].strip()
        result[child] = {
            "Edge_ID": row["Edge_ID"].strip(),
            "Parent_node": row["Parent_node"].strip(),
            "Child_node": child,
            "Branch_length": float(row["Branch_length"]),
            "Regime_3": row["Regime_3"].strip().upper(),
            "Regime_5": row.get("Regime_5", "").strip().upper() or
                        row["Regime_3"].strip().upper(),
            "Terminal_branch": row.get("Terminal_branch", "NA").strip() or "NA",
            "Descendant_tip_count": row.get("Descendant_tip_count", "NA").strip() or "NA",
            "Descendant_tips": row.get("Descendant_tips", "NA").strip() or "NA",
        }
    return result


def preorder_nodes(tree):
    result = []
    stack = [tree["root"]]
    while stack:
        node = stack.pop()
        result.append(node)
        stack.extend(reversed(tree["children"].get(node, [])))
    return result


def normalize_rows(values, label, np):
    sums = values.sum(axis=1, keepdims=True)
    if np.any(~np.isfinite(sums)) or np.any(sums <= 0):
        raise RuntimeError("Non-positive or non-finite message normalization at {}".format(label))
    return values / sums


def make_integrated_kernels(
        generator, branch_length, destination, source_indices,
        expm, expm_frechet, np):
    """Return P(t), state-dwell kernels, and source->destination jump kernels."""
    n = generator.shape[0]
    transition = expm(generator * branch_length)
    dwell_kernels = np.empty((n, n, n), dtype=float)
    event_kernels = np.empty((len(source_indices), n, n), dtype=float)
    frechet_error = 0.0

    def integrate_selector(selector):
        nonlocal frechet_error
        block = np.zeros((2 * n, 2 * n), dtype=float)
        block[:n, :n] = generator
        block[n:, n:] = generator
        block[:n, n:] = selector
        kernel = expm(block * branch_length)[:n, n:]
        # Independent numerical identity: the block exponential equals the
        # Frechet derivative of exp(Gt) in direction selector*t.
        frechet = expm_frechet(
            generator * branch_length,
            selector * branch_length,
            compute_expm=False,
        )
        frechet_error = max(frechet_error, float(np.max(np.abs(kernel - frechet))))
        return kernel

    for state in range(n):
        selector = np.zeros((n, n), dtype=float)
        selector[state, state] = 1.0
        dwell_kernels[state] = integrate_selector(selector)
    for k, source in enumerate(source_indices):
        selector = np.zeros((n, n), dtype=float)
        selector[source, destination] = generator[source, destination]
        event_kernels[k] = integrate_selector(selector)
    return transition, dwell_kernels, event_kernels, frechet_error


def format_number(value):
    return "{:.12g}".format(float(value))


def main():
    args = parse_args()
    started = time.time()
    core.ensure_parent(args.out_prefix)
    np, scipy, unused_minimize, unused_chi2, torch = core.require_dependencies()
    from scipy.linalg import expm, expm_frechet

    species, groups = core.load_tip_order(args.tip_order)
    codes, weights, pattern_ids = core.load_patterns(
        args.patterns, len(species), np, args.max_patterns
    )
    tree = core.load_tree_edges(args.branch_regimes, species)
    edge_metadata = load_edge_metadata(args.branch_regimes)
    theta_np, parameter_names = load_theta(args.parameter_estimates, args.model, np)
    device = torch.device("cpu")
    objective = fit.FineRegimeLikelihood(
        args.model, codes[:1], weights[:1], species, tree, np, torch, device,
        chunk_size=1, report_every=0
    )
    theta = torch.tensor(theta_np, dtype=torch.float64, device=device)
    with torch.no_grad():
        qs_torch, root_pi_torch, tree_scale_torch = objective.build_qs(theta)
    qs = {key: value.cpu().numpy().astype(float, copy=True)
          for key, value in qs_torch.items()}
    root_pi = root_pi_torch.cpu().numpy().astype(float, copy=True)
    tree_scale = float(tree_scale_torch.cpu())

    state_count = len(fine.STATE_NAMES)
    destination = fine.STATE_NAMES.index(args.destination_state)
    source_indices = [i for i in range(state_count) if i != destination]
    source_names = [fine.STATE_NAMES[i] for i in source_indices]
    focal_tip_indices = [
        i for i, sp in enumerate(species)
        if groups[sp].strip().upper() == args.focal_tip_group.strip().upper()
    ]
    if not focal_tip_indices:
        raise RuntimeError("No tips found for focal group {}".format(args.focal_tip_group))
    destination_code = fine.CODE_ORDER.index(destination_tip_code(args.destination_state))
    focal_observed_mask = np.any(
        codes[:, focal_tip_indices] == destination_code, axis=1
    )
    scope_masks = {
        "ALL_SITES": np.ones(len(weights), dtype=bool),
        "FOCAL_EXACT_{}_SITES".format(args.destination_state): focal_observed_mask,
    }
    target_children = [
        child for child, (unused_length, regime, unused_edge) in
        tree["edge_by_child"].items() if regime == args.target_regime
    ]
    if not target_children:
        raise RuntimeError("No branches found for target regime {}".format(args.target_regime))
    target_subregimes = sorted({
        edge_metadata[child]["Regime_5"] for child in target_children
    })

    transitions = {}
    dwell_kernels = {}
    event_kernels = {}
    generators = {}
    max_transition_row_error = 0.0
    minimum_transition_entry = float("inf")
    max_frechet_error = 0.0
    for child, (length, regime, unused_edge_id) in tree["edge_by_child"].items():
        generator = qs[regime] * tree_scale
        transition, dwell, events, frechet_error = make_integrated_kernels(
            generator, float(length), destination, source_indices,
            expm, expm_frechet, np
        )
        transitions[child] = transition
        dwell_kernels[child] = dwell
        event_kernels[child] = events
        generators[child] = generator
        max_transition_row_error = max(
            max_transition_row_error,
            float(np.max(np.abs(transition.sum(axis=1) - 1.0))),
        )
        minimum_transition_entry = min(minimum_transition_entry, float(transition.min()))
        max_frechet_error = max(max_frechet_error, frechet_error)
    if max_transition_row_error > 1e-8 or minimum_transition_entry < -1e-10:
        raise RuntimeError(
            "Invalid transition matrices: row_error={}, minimum={}".format(
                max_transition_row_error, minimum_transition_entry
            )
        )

    tip_lookup = np.asarray([
        [1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1],
        [0, 1, 1, 1, 1, 1],
        [1, 1, 1, 1, 1, 1],
    ], dtype=float)
    tip_index = {sp: i for i, sp in enumerate(species)}
    preorder = preorder_nodes(tree)
    pattern_count = len(weights)
    site_count = float(weights.sum())
    source_count = len(source_indices)
    pattern_events = np.zeros((pattern_count, source_count), dtype=float)
    pattern_endpoints = np.zeros((pattern_count, source_count), dtype=float)
    subregime_pattern_events = {}
    subregime_pattern_endpoints = {}
    if args.write_subregime_pattern_table:
        subregime_pattern_events = {
            name: np.zeros((pattern_count, source_count), dtype=float)
            for name in target_subregimes
        }
        subregime_pattern_endpoints = {
            name: np.zeros((pattern_count, source_count), dtype=float)
            for name in target_subregimes
        }
    branch_totals = {}
    for child in target_children:
        branch_totals[child] = {}
        for scope_name in scope_masks:
            branch_totals[child][scope_name] = {
                "dwell": np.zeros(source_count, dtype=float),
                "events": np.zeros(source_count, dtype=float),
                "endpoints": np.zeros(source_count, dtype=float),
            }
    minimum_denominator = float("inf")
    minimum_dwell_before_clip = float("inf")
    max_dwell_identity_error = 0.0
    minimum_event_minus_endpoint = float("inf")

    chunk_number = 0
    for start in range(0, pattern_count, args.chunk_size):
        end = min(start + args.chunk_size, pattern_count)
        chunk_number += 1
        code_chunk = codes[start:end]
        chunk_weights = weights[start:end]
        batch = end - start

        inside = {}
        messages = {}
        for sp, column in tip_index.items():
            inside[sp] = normalize_rows(tip_lookup[code_chunk[:, column]], sp, np)
        for node in tree["postorder_internal"]:
            value = np.ones((batch, state_count), dtype=float)
            for child in tree["children"][node]:
                message = inside[child] @ transitions[child].T
                messages[child] = message
                value *= message
            inside[node] = normalize_rows(value, node, np)

        outside = {
            tree["root"]: np.repeat(root_pi[None, :], batch, axis=0)
        }
        for parent in preorder:
            children = tree["children"].get(parent, [])
            if not children:
                continue
            for child in children:
                context = outside[parent].copy()
                for sibling in children:
                    if sibling != child:
                        context *= messages[sibling]
                context = normalize_rows(context, "outside:" + child, np)
                child_inside = inside[child]
                transition = transitions[child]
                denominator = np.einsum(
                    "bi,ij,bj->b", context, transition, child_inside,
                    optimize=True,
                )
                if np.any(~np.isfinite(denominator)) or np.any(denominator <= 0):
                    raise RuntimeError("Invalid edge posterior denominator for {}".format(child))
                minimum_denominator = min(minimum_denominator, float(denominator.min()))
                outside_child = context @ transition
                outside[child] = normalize_rows(outside_child, "child:" + child, np)

                if child not in branch_totals:
                    continue
                all_dwell_num = np.einsum(
                    "bi,kij,bj->bk", context, dwell_kernels[child], child_inside,
                    optimize=True,
                )
                all_dwell = all_dwell_num / denominator[:, None]
                minimum_dwell_before_clip = min(
                    minimum_dwell_before_clip, float(all_dwell.min())
                )
                if all_dwell.min() < -1e-8:
                    raise RuntimeError("Materially negative posterior dwell time on {}".format(child))
                all_dwell = np.maximum(all_dwell, 0.0)
                length = tree["edge_by_child"][child][0]
                max_dwell_identity_error = max(
                    max_dwell_identity_error,
                    float(np.max(np.abs(all_dwell.sum(axis=1) - length))),
                )
                source_dwell = all_dwell[:, source_indices]
                event_num = np.einsum(
                    "bi,kij,bj->bk", context, event_kernels[child], child_inside,
                    optimize=True,
                )
                events = event_num / denominator[:, None]
                if events.min() < -1e-8:
                    raise RuntimeError("Materially negative expected event count on {}".format(
                        child))
                events = np.maximum(events, 0.0)
                endpoints = np.column_stack([
                    context[:, source] * transition[source, destination] *
                    child_inside[:, destination] / denominator
                    for source in source_indices
                ])
                minimum_event_minus_endpoint = min(
                    minimum_event_minus_endpoint,
                    float(np.min(events.sum(axis=1) - endpoints.sum(axis=1))),
                )
                if minimum_event_minus_endpoint < -1e-7:
                    raise RuntimeError(
                        "Expected entries are smaller than non-destination endpoint changes"
                    )
                pattern_events[start:end] += events
                pattern_endpoints[start:end] += endpoints
                if args.write_subregime_pattern_table:
                    subregime_name = edge_metadata[child]["Regime_5"]
                    subregime_pattern_events[subregime_name][start:end] += events
                    subregime_pattern_endpoints[subregime_name][start:end] += endpoints
                for scope_name, scope_mask in scope_masks.items():
                    scoped_weights = chunk_weights * scope_mask[start:end]
                    totals = branch_totals[child][scope_name]
                    totals["dwell"] += scoped_weights @ source_dwell
                    totals["events"] += scoped_weights @ events
                    totals["endpoints"] += scoped_weights @ endpoints

        if args.report_every_chunks and chunk_number % args.report_every_chunks == 0:
            print(
                "[events] patterns {:,}-{:,} / {:,}".format(start + 1, end, pattern_count),
                flush=True,
            )

    if max_dwell_identity_error > 1e-7:
        raise RuntimeError("Dwell-time identity failed: {}".format(max_dwell_identity_error))

    scope_totals = {
        scope_name: {
            "dwell": np.zeros(source_count, dtype=float),
            "events": np.zeros(source_count, dtype=float),
            "endpoints": np.zeros(source_count, dtype=float),
        }
        for scope_name in scope_masks
    }
    subregime = defaultdict(lambda: {
        "dwell": np.zeros(source_count, dtype=float),
        "events": np.zeros(source_count, dtype=float),
        "endpoints": np.zeros(source_count, dtype=float),
        "edges": set(),
        "length": 0.0,
    })
    branch_rows = []
    for child in target_children:
        metadata = edge_metadata[child]
        generator = generators[child]
        for scope_name, scope_mask in scope_masks.items():
            totals = branch_totals[child][scope_name]
            scope_totals[scope_name]["dwell"] += totals["dwell"]
            scope_totals[scope_name]["events"] += totals["events"]
            scope_totals[scope_name]["endpoints"] += totals["endpoints"]
            group = subregime[(scope_name, metadata["Regime_5"])]
            group["dwell"] += totals["dwell"]
            group["events"] += totals["events"]
            group["endpoints"] += totals["endpoints"]
            group["edges"].add(metadata["Edge_ID"])
            group["length"] += metadata["Branch_length"]
            scoped_site_count = float(weights[scope_mask].sum())
            for k, (source_index, source_name) in enumerate(
                    zip(source_indices, source_names)):
                branch_rows.append({
                    "Scope": scope_name,
                    "Sites_in_scope": int(round(scoped_site_count)),
                    **metadata,
                    "Source_state": source_name,
                    "Source_definition": SOURCE_MEANINGS[source_name],
                    "Destination_state": args.destination_state,
                    "Effective_rate_to_destination": format_number(
                        generator[source_index, destination]),
                    "Posterior_expected_dwell_time": format_number(totals["dwell"][k]),
                    "Posterior_expected_events": format_number(totals["events"][k]),
                    "Posterior_expected_endpoint_changes": format_number(
                        totals["endpoints"][k]),
                    "Expected_events_per_1000_sites": format_number(
                        totals["events"][k] / scoped_site_count * 1000.0
                        if scoped_site_count else 0.0),
                })

    event_reconciliation_error = 0.0
    endpoint_reconciliation_error = 0.0
    for scope_name, scope_mask in scope_masks.items():
        scoped_weights = weights * scope_mask
        weighted_pattern_events = scoped_weights @ pattern_events
        weighted_pattern_endpoints = scoped_weights @ pattern_endpoints
        totals = scope_totals[scope_name]
        event_error = float(np.max(np.abs(
            weighted_pattern_events - totals["events"])))
        endpoint_error = float(np.max(np.abs(
            weighted_pattern_endpoints - totals["endpoints"])))
        event_reconciliation_error = max(event_reconciliation_error, event_error)
        endpoint_reconciliation_error = max(
            endpoint_reconciliation_error, endpoint_error)
        scope_event_total = float(totals["events"].sum())
        scope_endpoint_total = float(totals["endpoints"].sum())
        if scope_event_total <= 0 or scope_endpoint_total <= 0:
            raise RuntimeError("No posterior entries inferred for scope {}".format(
                scope_name))
        if event_error > max(1e-7, scope_event_total * 1e-10):
            raise RuntimeError("Pattern/branch event reconciliation failed for {}".format(
                scope_name))
        if endpoint_error > max(1e-7, scope_endpoint_total * 1e-10):
                raise RuntimeError(
                    "Pattern/branch endpoint reconciliation failed for {}".format(
                    scope_name))

    subregime_event_reconciliation_error = 0.0
    subregime_endpoint_reconciliation_error = 0.0
    if args.write_subregime_pattern_table:
        for scope_name, scope_mask in scope_masks.items():
            scoped_weights = weights * scope_mask
            for group_name in target_subregimes:
                values = subregime[(scope_name, group_name)]
                pattern_event_total = (
                    scoped_weights @ subregime_pattern_events[group_name]
                )
                pattern_endpoint_total = (
                    scoped_weights @ subregime_pattern_endpoints[group_name]
                )
                event_error = float(np.max(np.abs(
                    pattern_event_total - values["events"])))
                endpoint_error = float(np.max(np.abs(
                    pattern_endpoint_total - values["endpoints"])))
                subregime_event_reconciliation_error = max(
                    subregime_event_reconciliation_error, event_error)
                subregime_endpoint_reconciliation_error = max(
                    subregime_endpoint_reconciliation_error, endpoint_error)
                event_total = float(values["events"].sum())
                endpoint_total = float(values["endpoints"].sum())
                if event_error > max(1e-7, event_total * 1e-10):
                    raise RuntimeError(
                        "Subregime pattern/branch event reconciliation failed "
                        "for {}:{}".format(scope_name, group_name))
                if endpoint_error > max(1e-7, endpoint_total * 1e-10):
                    raise RuntimeError(
                        "Subregime pattern/branch endpoint reconciliation failed "
                        "for {}:{}".format(scope_name, group_name))

    total_events = float(scope_totals["ALL_SITES"]["events"].sum())
    total_endpoints = float(scope_totals["ALL_SITES"]["endpoints"].sum())
    representative_generator = qs[args.target_regime] * tree_scale
    source_rows = []
    for scope_name, scope_mask in scope_masks.items():
        totals = scope_totals[scope_name]
        scope_event_total = float(totals["events"].sum())
        scope_endpoint_total = float(totals["endpoints"].sum())
        scoped_site_count = float(weights[scope_mask].sum())
        for k, (source_index, source_name) in enumerate(zip(source_indices, source_names)):
            source_rows.append({
                "Scope": scope_name,
                "Sites_in_scope": int(round(scoped_site_count)),
                "Target_regime": args.target_regime,
                "Source_state": source_name,
                "Source_definition": SOURCE_MEANINGS[source_name],
                "Destination_state": args.destination_state,
                "Destination_definition": SOURCE_MEANINGS[args.destination_state],
                "Effective_rate_to_destination": format_number(
                    representative_generator[source_index, destination]),
                "Posterior_expected_dwell_time": format_number(totals["dwell"][k]),
                "Posterior_expected_events": format_number(totals["events"][k]),
                "Event_contribution_fraction": format_number(
                    totals["events"][k] / scope_event_total),
                "Event_contribution_percent": format_number(
                    totals["events"][k] / scope_event_total * 100.0),
                "Expected_events_per_1000_sites": format_number(
                    totals["events"][k] / scoped_site_count * 1000.0),
                "Posterior_expected_endpoint_changes": format_number(
                    totals["endpoints"][k]),
                "Endpoint_contribution_fraction": format_number(
                    totals["endpoints"][k] / scope_endpoint_total),
                "Endpoint_contribution_percent": format_number(
                    totals["endpoints"][k] / scope_endpoint_total * 100.0),
            })

    subregime_rows = []
    for scope_name, group_name in sorted(subregime):
        values = subregime[(scope_name, group_name)]
        group_event_total = float(values["events"].sum())
        group_endpoint_total = float(values["endpoints"].sum())
        scoped_site_count = float(weights[scope_masks[scope_name]].sum())
        for k, (source_index, source_name) in enumerate(zip(source_indices, source_names)):
            subregime_rows.append({
                "Scope": scope_name,
                "Sites_in_scope": int(round(scoped_site_count)),
                "Regime_5": group_name,
                "Edge_count": len(values["edges"]),
                "Total_branch_length": format_number(values["length"]),
                "Source_state": source_name,
                "Source_definition": SOURCE_MEANINGS[source_name],
                "Destination_state": args.destination_state,
                "Effective_rate_to_destination": format_number(
                    representative_generator[source_index, destination]),
                "Posterior_expected_dwell_time": format_number(values["dwell"][k]),
                "Posterior_expected_events": format_number(values["events"][k]),
                "Within_subregime_event_fraction": format_number(
                    values["events"][k] / group_event_total if group_event_total else 0.0),
                "Posterior_expected_endpoint_changes": format_number(values["endpoints"][k]),
                "Within_subregime_endpoint_fraction": format_number(
                    values["endpoints"][k] / group_endpoint_total
                    if group_endpoint_total else 0.0),
            })

    core.write_tsv(
        args.out_prefix + "_source_summary.tsv",
        list(source_rows[0]), source_rows,
    )
    core.write_tsv(
        args.out_prefix + "_branch_source_summary.tsv",
        list(branch_rows[0]), branch_rows,
    )
    core.write_tsv(
        args.out_prefix + "_subregime_source_summary.tsv",
        list(subregime_rows[0]), subregime_rows,
    )

    pattern_table_path = args.out_prefix + "_pattern_source_expectations.tsv"
    if not args.no_pattern_table:
        fields = [
            "Pattern_ID", "Weight",
            "Focal_group_exact_{}_observed".format(args.destination_state),
        ]
        for source_name in source_names:
            fields.extend([
                "Expected_{}_to_{}_events_per_site".format(
                    source_name, args.destination_state),
                "Expected_{}_to_{}_endpoint_changes_per_site".format(
                    source_name, args.destination_state),
            ])
        fields.extend([
            "Expected_all_sources_to_{}_events_per_site".format(args.destination_state),
            "Expected_all_sources_to_{}_endpoint_changes_per_site".format(
                args.destination_state),
        ])
        core.ensure_parent(pattern_table_path)
        with open(pattern_table_path, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            for row_index, pattern_id in enumerate(pattern_ids):
                row = {
                    "Pattern_ID": pattern_id,
                    "Weight": int(weights[row_index]),
                    "Focal_group_exact_{}_observed".format(
                        args.destination_state):
                        "YES" if focal_observed_mask[row_index] else "NO",
                }
                for k, source_name in enumerate(source_names):
                    row["Expected_{}_to_{}_events_per_site".format(
                        source_name, args.destination_state)] = format_number(
                            pattern_events[row_index, k])
                    row["Expected_{}_to_{}_endpoint_changes_per_site".format(
                        source_name, args.destination_state)] = format_number(
                            pattern_endpoints[row_index, k])
                row["Expected_all_sources_to_{}_events_per_site".format(
                    args.destination_state)] = format_number(pattern_events[row_index].sum())
                row["Expected_all_sources_to_{}_endpoint_changes_per_site".format(
                    args.destination_state)] = format_number(
                        pattern_endpoints[row_index].sum())
                writer.writerow(row)

    subregime_pattern_table_path = (
        args.out_prefix + "_pattern_subregime_source_expectations.tsv"
    )
    if args.write_subregime_pattern_table:
        fields = [
            "Pattern_ID", "Weight",
            "Focal_group_exact_{}_observed".format(args.destination_state),
            "Regime_5",
        ]
        for source_name in source_names:
            fields.extend([
                "Expected_{}_to_{}_events_per_site".format(
                    source_name, args.destination_state),
                "Expected_{}_to_{}_endpoint_changes_per_site".format(
                    source_name, args.destination_state),
            ])
        core.ensure_parent(subregime_pattern_table_path)
        with open(
            subregime_pattern_table_path, "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.DictWriter(
                handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            for row_index, pattern_id in enumerate(pattern_ids):
                for group_name in target_subregimes:
                    row = {
                        "Pattern_ID": pattern_id,
                        "Weight": int(weights[row_index]),
                        "Focal_group_exact_{}_observed".format(
                            args.destination_state):
                            "YES" if focal_observed_mask[row_index] else "NO",
                        "Regime_5": group_name,
                    }
                    for k, source_name in enumerate(source_names):
                        row["Expected_{}_to_{}_events_per_site".format(
                            source_name, args.destination_state)] = format_number(
                                subregime_pattern_events[group_name][row_index, k])
                        row["Expected_{}_to_{}_endpoint_changes_per_site".format(
                            source_name, args.destination_state)] = format_number(
                                subregime_pattern_endpoints[group_name][row_index, k])
                    writer.writerow(row)

    testing = args.max_patterns is not None
    elapsed = time.time() - started
    qc_rows = [
        {"Metric": "Run_status", "Value": "TESTING_ONLY" if testing else "PASS"},
        {"Metric": "Model", "Value": args.model},
        {"Metric": "Parameter_estimates_file", "Value": os.path.abspath(args.parameter_estimates)},
        {"Metric": "Patterns_file", "Value": os.path.abspath(args.patterns)},
        {"Metric": "Tip_order_file", "Value": os.path.abspath(args.tip_order)},
        {"Metric": "Branch_regimes_file", "Value": os.path.abspath(args.branch_regimes)},
        {"Metric": "States", "Value": ",".join(fine.STATE_NAMES)},
        {"Metric": "Target_regime", "Value": args.target_regime},
        {"Metric": "Focal_tip_group", "Value": args.focal_tip_group},
        {"Metric": "Focal_tip_count", "Value": len(focal_tip_indices)},
        {"Metric": "Destination_state", "Value": args.destination_state},
        {"Metric": "Source_states", "Value": ",".join(source_names)},
        {"Metric": "Patterns_used", "Value": pattern_count},
        {"Metric": "Sites_represented", "Value": int(round(site_count))},
        {"Metric": "Patterns_with_focal_exact_destination", "Value": int(
            focal_observed_mask.sum())},
        {"Metric": "Sites_with_focal_exact_destination", "Value": int(round(
            weights[focal_observed_mask].sum()))},
        {"Metric": "Species_count", "Value": len(species)},
        {"Metric": "Tree_edges", "Value": tree["edge_count"]},
        {"Metric": "Target_edges", "Value": len(target_children)},
        {"Metric": "Target_total_branch_length", "Value": format_number(sum(
            tree["edge_by_child"][child][0] for child in target_children))},
        {"Metric": "Tree_scale", "Value": format_number(tree_scale)},
        {"Metric": "Transition_row_sum_max_abs_error", "Value": format_number(max_transition_row_error)},
        {"Metric": "Minimum_transition_probability", "Value": format_number(minimum_transition_entry)},
        {"Metric": "Dwell_kernel_vs_frechet_max_abs_error", "Value": format_number(max_frechet_error)},
        {"Metric": "Dwell_time_identity_max_abs_error", "Value": format_number(max_dwell_identity_error)},
        {"Metric": "Minimum_posterior_denominator", "Value": format_number(minimum_denominator)},
        {"Metric": "Minimum_dwell_before_clipping", "Value": format_number(minimum_dwell_before_clip)},
        {"Metric": "Minimum_total_events_minus_endpoint_changes", "Value": format_number(
            minimum_event_minus_endpoint)},
        {"Metric": "Pattern_branch_event_reconciliation_max_abs_error", "Value": format_number(event_reconciliation_error)},
        {"Metric": "Pattern_branch_endpoint_reconciliation_max_abs_error", "Value": format_number(endpoint_reconciliation_error)},
        {"Metric": "Subregime_pattern_branch_event_reconciliation_max_abs_error", "Value": format_number(subregime_event_reconciliation_error)},
        {"Metric": "Subregime_pattern_branch_endpoint_reconciliation_max_abs_error", "Value": format_number(subregime_endpoint_reconciliation_error)},
        {"Metric": "Posterior_expected_events_into_destination", "Value": format_number(total_events)},
        {"Metric": "Posterior_expected_endpoint_changes_into_destination", "Value": format_number(total_endpoints)},
        {"Metric": "Focal_exact_destination_expected_events", "Value": format_number(
            scope_totals["FOCAL_EXACT_{}_SITES".format(args.destination_state)][
                "events"].sum())},
        {"Metric": "Focal_exact_destination_expected_endpoint_changes", "Value": format_number(
            scope_totals["FOCAL_EXACT_{}_SITES".format(args.destination_state)][
                "endpoints"].sum())},
        {"Metric": "Pattern_table_written", "Value": "NO" if args.no_pattern_table else "YES"},
        {"Metric": "Subregime_pattern_table_written", "Value": "YES" if args.write_subregime_pattern_table else "NO"},
        {"Metric": "Testing_max_patterns", "Value": args.max_patterns if testing else "NONE"},
        {"Metric": "Elapsed_seconds", "Value": format_number(elapsed)},
    ]
    core.write_tsv(args.out_prefix + "_run_qc.tsv", ["Metric", "Value"], qc_rows)
    parameter_rows = [
        {"Parameter": "Event_definition", "Value": "posterior expected continuous-time jumps i->{}".format(args.destination_state)},
        {"Parameter": "Event_identity", "Value": "E[N_i_to_{}|tips] uses the CTMC jump kernel inside the tree posterior".format(args.destination_state)},
        {"Parameter": "Dwell_time_note", "Value": "posterior dwell time measures source opportunity but is not multiplied by the raw rate after conditioning on future tip data"},
        {"Parameter": "Endpoint_definition", "Value": "posterior probability parent=i and child={} per target edge".format(args.destination_state)},
        {"Parameter": "Contribution_denominator", "Value": "sum of expected entries into {} over all other source states and target branches".format(args.destination_state)},
        {"Parameter": "Primary_scope", "Value": "FOCAL_EXACT_{}_SITES: at least one focal-group tip has an observation in its peak interval".format(args.destination_state)},
        {"Parameter": "Background_scope", "Value": "ALL_SITES: global event flux across all analyzed homologous sites"},
        {"Parameter": "Ascertainment_note", "Value": "posterior mapping is conditional on each observed non-all-A pattern; fitted parameters include ascertainment correction"},
        {"Parameter": "Interpretation_limit", "Value": "event proportions are flux contributions, not exclusive last-origin assignments of extant peak-window introns"},
        {"Parameter": "Pattern_table_use", "Value": "supports site resampling and joining through the existing site_to_pattern table"},
        {"Parameter": "Subregime_pattern_table_use", "Value": "supports stem-versus-crown source-composition bootstrap"},
    ]
    core.write_tsv(
        args.out_prefix + "_analysis_parameters.tsv",
        ["Parameter", "Value"], parameter_rows,
    )
    print(
        "{}: {:.6f} posterior expected entries into {} across {} {} branches; "
        "elapsed {:.1f}s.".format(
            "TESTING_ONLY" if testing else "PASS", total_events,
            args.destination_state, len(target_children), args.target_regime, elapsed,
        ),
        flush=True,
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write("ERROR: {}\n".format(exc))
        sys.exit(1)
