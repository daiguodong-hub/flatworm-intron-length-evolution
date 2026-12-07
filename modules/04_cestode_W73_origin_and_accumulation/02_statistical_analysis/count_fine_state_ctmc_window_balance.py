#!/usr/bin/env python3
"""Posterior CTMC exits, occupancy and entry/exit identity for a peak window.

The identity E[entries-exits|tips] = P(child=window|tips)-P(parent=window|tips)
holds independently on each branch and tip pattern. Posterior dwell is a
time-occupancy measurement, not an unconditional residence lifetime.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import time

import benchmark_fine_state_ctmc as fine
import count_fine_state_ctmc_events as entry
import fit_branch_regime_ctmc as core
import fit_fine_state_ctmc as fit


def args_parser():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("patterns", "tip-order", "branch-regimes", "parameter-estimates", "out-prefix"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--model", default="F3")
    p.add_argument("--target-regime", required=True, choices=("CESTODA", "TREMATODA"))
    p.add_argument("--window-state", required=True, choices=("34", "73"))
    p.add_argument("--chunk-size", type=int, default=1000)
    p.add_argument("--max-patterns", type=int)
    p.add_argument("--report-every-chunks", type=int, default=10)
    p.add_argument("--no-pattern-table", action="store_true")
    args = p.parse_args()
    if args.model != "F3" or args.chunk_size <= 0 or args.report_every_chunks < 0:
        p.error("F3 and positive chunk-size are required")
    if args.max_patterns is not None and args.max_patterns <= 0:
        p.error("max-patterns must be positive")
    return args


def jump_kernel(generator, length, source, destination, expm, expm_frechet, np):
    n = generator.shape[0]
    selector = np.zeros((n, n), dtype=float)
    selector[source, destination] = generator[source, destination]
    block = np.zeros((2*n, 2*n), dtype=float)
    block[:n, :n] = generator
    block[n:, n:] = generator
    block[:n, n:] = selector
    value = expm(block * length)[:n, n:]
    check = expm_frechet(generator * length, selector * length, compute_expm=False)
    return value, float(np.max(np.abs(value - check)))


def compute():
    args = args_parser()
    started = time.time()
    core.ensure_parent(args.out_prefix)
    np, unused_scipy, unused_minimize, unused_chi2, torch = core.require_dependencies()
    from scipy.linalg import expm, expm_frechet

    species, unused_groups = core.load_tip_order(args.tip_order)
    codes, weights, pattern_ids = core.load_patterns(
        args.patterns, len(species), np, args.max_patterns)
    tree = core.load_tree_edges(args.branch_regimes, species)
    theta_np, unused_names = entry.load_theta(args.parameter_estimates, args.model, np)
    objective = fit.FineRegimeLikelihood(
        args.model, codes[:1], weights[:1], species, tree, np, torch,
        torch.device("cpu"), chunk_size=1, report_every=0)
    with torch.no_grad():
        qs_t, root_t, scale_t = objective.build_qs(
            torch.tensor(theta_np, dtype=torch.float64))
    qs = {name: q.cpu().numpy().astype(float, copy=True) for name, q in qs_t.items()}
    root_pi = root_t.cpu().numpy().astype(float, copy=True)
    tree_scale = float(scale_t.cpu())
    focal = fine.STATE_NAMES.index(args.window_state)
    others = [i for i in range(len(fine.STATE_NAMES)) if i != focal]
    target_children = [child for child, (length, regime, edge) in tree["edge_by_child"].items()
                       if regime == args.target_regime]
    if not target_children:
        raise RuntimeError("No focal-regime branches")
    transitions, dwell, entry_k, exit_k = {}, {}, {}, {}
    max_kernel_error = 0.0
    for child, (length, regime, unused_edge) in tree["edge_by_child"].items():
        generator = qs[regime] * tree_scale
        transition, all_dwell, entry_jump, error = entry.make_integrated_kernels(
            generator, length, focal, others, expm, expm_frechet, np)
        exit_jump = []
        for destination in others:
            kernel, this_error = jump_kernel(
                generator, length, focal, destination, expm, expm_frechet, np)
            exit_jump.append(kernel)
            error = max(error, this_error)
        transitions[child] = transition
        dwell[child] = all_dwell[focal]
        entry_k[child] = entry_jump
        exit_k[child] = np.stack(exit_jump)
        max_kernel_error = max(max_kernel_error, error)
        if float(np.max(np.abs(transition.sum(axis=1) - 1.0))) > 1e-8:
            raise RuntimeError("Transition-row identity failed")
    if max_kernel_error > 1e-8:
        raise RuntimeError("Frechet/block kernel disagreement")

    tip_lookup = np.asarray([
        [1,0,0,0,0,0], [0,1,0,0,0,0], [0,0,1,0,0,0],
        [0,0,0,1,0,0], [0,0,0,0,1,0], [0,0,0,0,0,1],
        [0,1,1,1,1,1], [1,1,1,1,1,1],
    ], dtype=float)
    tip_index = {sp: i for i, sp in enumerate(species)}
    preorder = entry.preorder_nodes(tree)
    n_patterns = len(weights)
    pattern_entry = np.zeros((n_patterns, 5))
    pattern_exit = np.zeros((n_patterns, 5))
    pattern_dwell = np.zeros(n_patterns)
    pattern_delta = np.zeros(n_patterns)
    branch = {child: {"entry": np.zeros(5), "exit": np.zeros(5),
                      "dwell": 0.0, "delta": 0.0,
                      "parent_occ": 0.0, "child_occ": 0.0}
              for child in target_children}
    max_identity_error = 0.0
    max_nonneg_error = 0.0
    max_dwell_error = 0.0

    for start in range(0, n_patterns, args.chunk_size):
        end = min(start + args.chunk_size, n_patterns)
        batch = end - start
        inside, messages = {}, {}
        for sp, col in tip_index.items():
            inside[sp] = entry.normalize_rows(tip_lookup[codes[start:end, col]], sp, np)
        for node in tree["postorder_internal"]:
            value = np.ones((batch, 6))
            for child in tree["children"][node]:
                msg = inside[child] @ transitions[child].T
                messages[child] = msg
                value *= msg
            inside[node] = entry.normalize_rows(value, node, np)
        outside = {tree["root"]: np.repeat(root_pi[None, :], batch, axis=0)}
        for parent in preorder:
            children = tree["children"].get(parent, [])
            for child in children:
                context = outside[parent].copy()
                for sibling in children:
                    if sibling != child:
                        context *= messages[sibling]
                context = entry.normalize_rows(context, "outside:" + child, np)
                c_inside = inside[child]
                trans = transitions[child]
                denominator = np.einsum("bi,ij,bj->b", context, trans, c_inside,
                                        optimize=True)
                if np.any(~np.isfinite(denominator)) or np.any(denominator <= 0):
                    raise RuntimeError("Invalid branch posterior denominator")
                outside[child] = entry.normalize_rows(context @ trans, "child:" + child, np)
                if child not in branch:
                    continue
                e = np.einsum("bi,kij,bj->bk", context, entry_k[child], c_inside,
                              optimize=True) / denominator[:, None]
                x = np.einsum("bi,kij,bj->bk", context, exit_k[child], c_inside,
                              optimize=True) / denominator[:, None]
                d = np.einsum("bi,ij,bj->b", context, dwell[child], c_inside,
                              optimize=True) / denominator
                parent_occ = context[:, focal] * (trans @ c_inside.T).T[:, focal] / denominator
                child_occ = (context @ trans)[:, focal] * c_inside[:, focal] / denominator
                delta = child_occ - parent_occ
                mismatch = e.sum(axis=1) - x.sum(axis=1) - delta
                max_identity_error = max(max_identity_error, float(np.max(np.abs(mismatch))))
                max_nonneg_error = min(max_nonneg_error, float(e.min()), float(x.min()),
                                       float(d.min()), float(parent_occ.min()), float(child_occ.min()))
                max_dwell_error = max(max_dwell_error,
                                      float(np.max(d - tree["edge_by_child"][child][0])))
                if max_identity_error > 1e-7 or max_nonneg_error < -1e-8 or max_dwell_error > 1e-7:
                    raise RuntimeError("Entry/exit/occupancy identity or positivity failed")
                e, x, d = np.maximum(e, 0), np.maximum(x, 0), np.maximum(d, 0)
                w = weights[start:end]
                pattern_entry[start:end] += e
                pattern_exit[start:end] += x
                pattern_dwell[start:end] += d
                pattern_delta[start:end] += delta
                b = branch[child]
                b["entry"] += w @ e
                b["exit"] += w @ x
                b["dwell"] += float(w @ d)
                b["delta"] += float(w @ delta)
                b["parent_occ"] += float(w @ parent_occ)
                b["child_occ"] += float(w @ child_occ)
        chunk_num = start // args.chunk_size + 1
        if args.report_every_chunks and chunk_num % args.report_every_chunks == 0:
            print(f"[balance] patterns {start+1:,}-{end:,} / {n_patterns:,}", flush=True)

    site_n = int(round(float(weights.sum())))
    total_length = sum(tree["edge_by_child"][child][0] for child in target_children)
    exposure = site_n * total_length
    totals = {key: sum((b[key] for b in branch.values())) for key in ("entry", "exit")}
    for key in ("dwell", "delta", "parent_occ", "child_occ"):
        totals[key] = sum(b[key] for b in branch.values())
    total_entry = float(totals["entry"].sum())
    total_exit = float(totals["exit"].sum())
    conservation_error = abs(total_entry - total_exit - totals["delta"])
    if conservation_error > max(1e-6, total_entry * 1e-9):
        raise RuntimeError("Weighted entry/exit conservation failed")
    route_rows = []
    for k, other in enumerate(others):
        route_rows.append({
            "Regime": args.target_regime, "Window_state": args.window_state,
            "Other_state": fine.STATE_NAMES[other],
            "Expected_entries_into_window": entry.format_number(totals["entry"][k]),
            "Expected_exits_from_window": entry.format_number(totals["exit"][k]),
            "Net_entries_minus_exits": entry.format_number(totals["entry"][k]-totals["exit"][k]),
            "Entry_flux_per_site_branch_length": entry.format_number(totals["entry"][k]/exposure),
            "Exit_flux_per_site_branch_length": entry.format_number(totals["exit"][k]/exposure),
        })
    summary = [{
        "Regime": args.target_regime, "Window_state": args.window_state,
        "Window_bp": "30-39" if args.window_state == "34" else "68-78",
        "Patterns": n_patterns, "Sites": site_n,
        "Target_branch_count": len(target_children),
        "Total_target_branch_length": entry.format_number(total_length),
        "Posterior_expected_entries": entry.format_number(total_entry),
        "Posterior_expected_exits": entry.format_number(total_exit),
        "Entries_minus_exits": entry.format_number(total_entry-total_exit),
        "Parent_to_child_occupancy_change": entry.format_number(totals["delta"]),
        "Entry_flux_per_site_branch_length": entry.format_number(total_entry/exposure),
        "Exit_flux_per_site_branch_length": entry.format_number(total_exit/exposure),
        "Net_flux_per_site_branch_length": entry.format_number((total_entry-total_exit)/exposure),
        "Posterior_window_dwell": entry.format_number(totals["dwell"]),
        "Posterior_window_dwell_fraction": entry.format_number(totals["dwell"]/exposure),
        "Parent_window_occupancy_sum": entry.format_number(totals["parent_occ"]),
        "Child_window_occupancy_sum": entry.format_number(totals["child_occ"]),
        "Dwell_interpretation": "TIME_OCCUPANCY_NOT_LIFETIME",
    }]
    branch_meta = entry.load_edge_metadata(args.branch_regimes)
    branch_rows = []
    for child in target_children:
        b = branch[child]
        meta = branch_meta[child]
        branch_rows.append({
            "Regime": args.target_regime, "Window_state": args.window_state,
            "Edge_ID": meta["Edge_ID"], "Parent_node": meta["Parent_node"],
            "Child_node": child, "Regime_5": meta["Regime_5"],
            "Branch_length": entry.format_number(meta["Branch_length"]),
            "Posterior_expected_entries": entry.format_number(b["entry"].sum()),
            "Posterior_expected_exits": entry.format_number(b["exit"].sum()),
            "Entries_minus_exits": entry.format_number(b["entry"].sum()-b["exit"].sum()),
            "Parent_to_child_occupancy_change": entry.format_number(b["delta"]),
            "Posterior_window_dwell": entry.format_number(b["dwell"]),
        })
    qc = [
        ("Run_status", "TESTING_ONLY" if args.max_patterns else "PASS"),
        ("Model", args.model), ("Target_regime", args.target_regime),
        ("Window_state", args.window_state),
        ("Parameter_estimates_file", os.path.abspath(args.parameter_estimates)),
        ("Patterns_file", os.path.abspath(args.patterns)),
        ("Tip_order_file", os.path.abspath(args.tip_order)),
        ("Branch_regimes_file", os.path.abspath(args.branch_regimes)),
        ("Tree_scale", entry.format_number(tree_scale)),
        ("Patterns_used", n_patterns), ("Sites_represented", site_n),
        ("Target_total_branch_length", entry.format_number(total_length)),
        ("Kernel_Frechet_max_abs_error", entry.format_number(max_kernel_error)),
        ("Pattern_branch_entry_exit_identity_max_abs_error", entry.format_number(max_identity_error)),
        ("Weighted_conservation_max_abs_error", entry.format_number(conservation_error)),
        ("Minimum_posterior_count_or_dwell", entry.format_number(max_nonneg_error)),
        ("Posterior_expected_entries", entry.format_number(total_entry)),
        ("Posterior_expected_exits", entry.format_number(total_exit)),
        ("Elapsed_seconds", entry.format_number(time.time()-started)),
    ]
    core.write_tsv(args.out_prefix + "_route_balance.tsv", list(route_rows[0]), route_rows)
    core.write_tsv(args.out_prefix + "_window_balance.tsv", list(summary[0]), summary)
    core.write_tsv(args.out_prefix + "_branch_balance.tsv", list(branch_rows[0]), branch_rows)
    if not args.no_pattern_table:
        path = args.out_prefix + "_pattern_balance.tsv"
        core.ensure_parent(path)
        fields = ["Pattern_ID", "Weight", "Expected_entries_per_site",
                  "Expected_exits_per_site", "Posterior_window_dwell_per_site",
                  "Parent_to_child_window_occupancy_change_per_site"]
        with open(path, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for i, pid in enumerate(pattern_ids):
                writer.writerow({
                    "Pattern_ID": pid, "Weight": int(weights[i]),
                    "Expected_entries_per_site": entry.format_number(pattern_entry[i].sum()),
                    "Expected_exits_per_site": entry.format_number(pattern_exit[i].sum()),
                    "Posterior_window_dwell_per_site": entry.format_number(pattern_dwell[i]),
                    "Parent_to_child_window_occupancy_change_per_site": entry.format_number(pattern_delta[i]),
                })
    core.write_tsv(args.out_prefix + "_run_qc.tsv", ["Metric", "Value"],
                   [{"Metric": key, "Value": value} for key, value in qc])
    print(f"PASS: {args.target_regime} {args.window_state} entries={total_entry:.3f}, "
          f"exits={total_exit:.3f}, occupancy change={totals['delta']:.3f}", flush=True)


if __name__ == "__main__":
    compute()
