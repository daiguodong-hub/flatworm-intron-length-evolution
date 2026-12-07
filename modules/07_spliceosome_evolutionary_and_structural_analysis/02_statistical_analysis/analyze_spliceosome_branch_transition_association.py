#!/usr/bin/env python3
"""Final branch-level association screen: spliceosome protein rates vs intron peak transitions.

Inputs are the fixed-topology spliceosome branch-rate table and the balanced F3
high-confidence pattern/branch event table. The response is a lower-bound
high-confidence event mass per reference-branch length, not a complete CTMC
transition rate. Tests use within-lineage crown/stem branches and stratified
permutation by branch type and regime. This is an association test, not causality.
"""
import argparse
import csv
import gzip
import math
import random
import re
from collections import Counter, defaultdict
from pathlib import Path


TARGETS = [
    ("Cestoda", "W34", "W34_ENTRY_FROM_OTHER"),
    ("Trematoda", "W34", "W34_ENTRY_FROM_OTHER"),
    ("Cestoda", "W73", "W73_ENTRY_FROM_OTHER"),
]
SENSITIVITY_EVENTS = [
    "W34_EXIT_TO_OTHER", "W73_EXIT_TO_OTHER", "W34_TO_W73", "W73_TO_W34"
]
SECONDARY_TARGETS = [
    ("Cestoda", "W34", "W34_RETENTION", "RETENTION"),
    ("Trematoda", "W34", "W34_RETENTION", "RETENTION"),
    ("Cestoda", "W73", "W73_RETENTION", "RETENTION"),
    ("Cestoda", "W34", "W34_EXIT_TO_OTHER", "EXIT"),
    ("Trematoda", "W34", "W34_EXIT_TO_OTHER", "EXIT"),
    ("Cestoda", "W73", "W73_EXIT_TO_OTHER", "EXIT"),
]


def read_tsv(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_gzip_tsv(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def canonical_split(side, all_tips):
    side = frozenset(side)
    other = frozenset(all_tips - set(side))
    if len(side) < len(other):
        chosen = side
    elif len(other) < len(side):
        chosen = other
    else:
        chosen = min(side, other, key=lambda x: tuple(sorted(x)))
    return ";".join(sorted(chosen))


def rank_average(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        rank = (i + 1 + j) / 2.0
        for k in range(i, j):
            ranks[order[k]] = rank
        i = j
    return ranks


def pearson(x, y):
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    dx = [v - mx for v in x]
    dy = [v - my for v in y]
    den = math.sqrt(sum(v * v for v in dx) * sum(v * v for v in dy))
    return sum(a * b for a, b in zip(dx, dy)) / den if den else 0.0


def spearman(x, y):
    return pearson(rank_average(x), rank_average(y))


def stratified_permutation_p(x, y, strata, observed, reps, rng):
    groups = defaultdict(list)
    for i, key in enumerate(strata):
        groups[key].append(i)
    exceed = 0
    for _ in range(reps):
        yp = list(y)
        for indexes in groups.values():
            vals = [y[i] for i in indexes]
            rng.shuffle(vals)
            for i, val in zip(indexes, vals):
                yp[i] = val
        if abs(spearman(x, yp)) >= abs(observed) - 1e-15:
            exceed += 1
    return (exceed + 1) / (reps + 1)


def bh_adjust(rows, p_key, q_key):
    valid = [(i, float(r[p_key])) for i, r in enumerate(rows)
             if r.get(p_key) not in (None, "NA", "")]
    valid.sort(key=lambda item: item[1])
    m = len(valid)
    q = [1.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        raw = valid[rank - 1][1] * m / rank
        running = min(running, raw)
        q[rank - 1] = min(1.0, running)
    for (index, _), value in zip(valid, q):
        rows[index][q_key] = f"{value:.8g}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--branch-rates", required=True)
    parser.add_argument("--events", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--permutations", type=int, default=9999)
    parser.add_argument("--seed", type=int, default=20261009)
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rates = read_tsv(args.branch_rates)
    events = read_gzip_tsv(args.events)
    required_rate = {"Component", "Scope", "Split_ID", "Descendant_tips_from_root",
                     "Regime", "Branch_type", "Reference_branch_length",
                     "Log2_tree_scaled_relative_rate", "Rate_callable"}
    required_event = {"Pattern_ID", "Pattern_weight", "Edge_ID", "Parent_node", "Child_node",
                      "Primary_event", "Primary_event_probability"}
    if not rates or not required_rate.issubset(rates[0]):
        raise RuntimeError("Rate table missing required columns")
    if not events or not required_event.issubset(events[0]):
        raise RuntimeError("Event table missing required columns")

    rate_groups = defaultdict(list)
    for row in rates:
        rate_groups[(row["Component"], row["Scope"])].append(row)
    tips_by_dataset = {}
    splits_by_dataset = {}
    for dataset, dataset_rows in rate_groups.items():
        tips_by_dataset[dataset] = set()
        splits_by_dataset[dataset] = set()
        for row in dataset_rows:
            tips_by_dataset[dataset].update(x for x in row["Descendant_tips_from_root"].split(";") if x)
            splits_by_dataset[dataset].add(row["Split_ID"])

    # The high-confidence event file repeats edges across site patterns. Rebuild
    # the observed rooted topology from its parent/child edge identifiers, then
    # map rooted descendant sets to the unrooted split key used by protein rates.
    edge_map = {}
    parent_children = defaultdict(set)
    for row in events:
        edge = row["Edge_ID"]
        pair = (row["Parent_node"], row["Child_node"])
        if edge in edge_map and edge_map[edge] != pair:
            raise RuntimeError("Conflicting parent/child assignment for " + edge)
        edge_map[edge] = pair
        parent_children[pair[0]].add(pair[1])

    memo = {}
    incomplete = set()
    visiting = set()

    def is_internal_node(node):
        return node == "ROOT" or re.fullmatch(r"N\d+", node) is not None

    def descendants(node):
        if node in memo:
            return memo[node]
        if not is_internal_node(node):
            memo[node] = frozenset([node])
            return memo[node]
        if node in visiting or len(parent_children.get(node, ())) != 2:
            incomplete.add(node)
            return None
        visiting.add(node)
        sides = [descendants(child) for child in sorted(parent_children[node])]
        visiting.remove(node)
        if any(side is None for side in sides):
            incomplete.add(node)
            return None
        memo[node] = frozenset().union(*sides)
        return memo[node]

    edge_descendants = {}
    for edge, (parent, child) in sorted(edge_map.items()):
        side = descendants(child)
        if side is not None:
            edge_descendants[edge] = side

    rows_by_edge = defaultdict(list)
    for row in events:
        rows_by_edge[row["Edge_ID"]].append(row)
    events_by_dataset_split = defaultdict(Counter)
    edge_audit = []
    for dataset, dataset_rows in sorted(rate_groups.items()):
        component, scope = dataset
        rate_tips = tips_by_dataset[dataset]
        rate_splits = splits_by_dataset[dataset]
        for edge, (parent, child) in sorted(edge_map.items()):
            side = edge_descendants.get(edge)
            reason = "MAPPED"
            split = ""
            if side is None:
                reason = "DESCENDANTS_INCOMPLETE_FROM_HIGH_CONFIDENCE_EDGE_SUBGRAPH"
            else:
                projected = set(side) & rate_tips
                if not projected or projected == rate_tips:
                    reason = "NO_INFORMATIVE_SPLIT_AFTER_TIP_PROJECTION"
                else:
                    split = canonical_split(projected, rate_tips)
                    if split not in rate_splits:
                        reason = "PROJECTED_SPLIT_NOT_FOUND_IN_RATE_DATASET"
                    else:
                        for row in rows_by_edge[edge]:
                            events_by_dataset_split[(component, scope, split)][row["Primary_event"]] += (
                                float(row["Pattern_weight"]) * float(row["Primary_event_probability"]))
            edge_audit.append({"Component": component, "Scope": scope, "Edge_ID": edge,
                               "Parent_node": parent, "Child_node": child,
                               "Descendant_tip_count": len(side) if side is not None else "NA",
                               "Rate_tree_tip_count": len(rate_tips), "Mapped_Split_ID": split,
                               "Mapping_status": reason})

    # All listed rate rows share the same species topology; use PRIMARY as the
    # prespecified analysis and other scopes only for direction sensitivity.
    components = sorted({r["Component"] for r in rates})
    scopes = sorted({r["Scope"] for r in rates})
    primary_results = []
    sensitivity_results = []
    secondary_results = []
    branch_rows_out = []
    primary_test_data = {}
    rng = random.Random(args.seed)
    target_lookup = {(group, window): event for group, window, event in TARGETS}

    for scope in scopes:
        for group, window, target_event in TARGETS:
            regime_name = group.upper() + "_CROWN"
            for component in components:
                selected = [r for r in rates
                            if r["Scope"] == scope and r["Component"] == component
                            and r["Rate_callable"] == "YES" and r["Regime"] == regime_name]
                selected.sort(key=lambda r: r["Split_ID"])
                if len(selected) < 5:
                    continue
                x = [float(r["Log2_tree_scaled_relative_rate"]) for r in selected]
                y = []
                strata = []
                event_n = 0
                for r in selected:
                    split = r["Split_ID"]
                    ref_len = float(r["Reference_branch_length"])
                    event_mass = events_by_dataset_split[(component, scope, split)][target_event]
                    event_n += event_mass > 0
                    # Count only high-confidence pattern mass; divide by branch
                    # duration to reduce the obvious opportunity-time effect.
                    y.append(math.log1p(event_mass / max(ref_len, 1e-12)))
                    strata.append((r["Branch_type"], r["Regime"]))
                    branch_rows_out.append({
                        "Component": component, "Scope": scope, "Group": group,
                        "Window": window, "Target_event": target_event,
                        "Split_ID": split,
                        "Descendant_tips_from_root": r["Descendant_tips_from_root"],
                        "Branch_type": r["Branch_type"], "Regime": r["Regime"],
                        "Reference_branch_length": r["Reference_branch_length"],
                        "Log2_tree_scaled_relative_rate": r["Log2_tree_scaled_relative_rate"],
                        "High_confidence_event_mass": f"{event_mass:.8g}",
                        "Event_mass_per_reference_branch_length": f"{event_mass / max(ref_len, 1e-12):.8g}",
                        "Interpretation": "high_confidence_event_mass_per_branch_length_not_full_CTMc_flux",
                    })
                corr = spearman(x, y)
                p = stratified_permutation_p(x, y, strata, corr, args.permutations, rng)
                result = {
                    "Component": component, "Scope": scope, "Group": group,
                    "Window": window, "Target_event": target_event,
                    "Branches_tested": len(selected), "Branches_with_high_confidence_entry": int(event_n),
                    "Spearman_rho": f"{corr:.8g}", "Permutation_P": f"{p:.8g}",
                    "FDR_PRIMARY_FAMILY": "NA", "Permutation_replicates": args.permutations,
                    "Strata": "Branch_type x lineage_crown_regime",
                    "Interpretation": "branch_level_association_not_causal_evidence",
                }
                if scope == "PRIMARY":
                    primary_results.append(result)
                    primary_test_data[(component, group, window)] = (selected, x, y, strata)
                else:
                    sensitivity_results.append(result)

    # Secondary dynamic controls distinguish entry from retention and exit.
    # They are corrected as one separate family from the prespecified entry tests.
    for scope in scopes:
        for group, window, target_event, dynamic_class in SECONDARY_TARGETS:
            regime_name = group.upper() + "_CROWN"
            for component in components:
                selected = [r for r in rates
                            if r["Scope"] == scope and r["Component"] == component
                            and r["Rate_callable"] == "YES" and r["Regime"] == regime_name]
                selected.sort(key=lambda r: r["Split_ID"])
                if len(selected) < 5:
                    continue
                x = [float(r["Log2_tree_scaled_relative_rate"]) for r in selected]
                y = []
                strata = []
                event_n = 0
                for r in selected:
                    split = r["Split_ID"]
                    ref_len = float(r["Reference_branch_length"])
                    event_mass = events_by_dataset_split[(component, scope, split)][target_event]
                    event_n += event_mass > 0
                    y.append(math.log1p(event_mass / max(ref_len, 1e-12)))
                    strata.append((r["Branch_type"], r["Regime"]))
                corr = spearman(x, y)
                p = stratified_permutation_p(x, y, strata, corr, args.permutations, rng)
                secondary_results.append({
                    "Component": component, "Scope": scope, "Group": group,
                    "Window": window, "Dynamic_class": dynamic_class,
                    "Target_event": target_event, "Branches_tested": len(selected),
                    "Branches_with_high_confidence_event": int(event_n),
                    "Spearman_rho": f"{corr:.8g}", "Permutation_P": f"{p:.8g}",
                    "FDR_PRIMARY_SECONDARY_FAMILY": "NA",
                    "Permutation_replicates": args.permutations,
                    "Interpretation": "secondary_branch_level_association_not_causal_evidence",
                })

    secondary_primary = [r for r in secondary_results if r["Scope"] == "PRIMARY"]
    bh_adjust(secondary_primary, "Permutation_P", "FDR_PRIMARY_SECONDARY_FAMILY")

    bh_adjust(primary_results, "Permutation_P", "FDR_PRIMARY_FAMILY")
    loo_results = []
    for (component, group, window), (selected, x, y, strata) in primary_test_data.items():
        full_rho = spearman(x, y)
        loo_rhos = []
        for leave_i, row in enumerate(selected):
            x_loo = x[:leave_i] + x[leave_i + 1:]
            y_loo = y[:leave_i] + y[leave_i + 1:]
            rho_loo = spearman(x_loo, y_loo)
            loo_rhos.append(rho_loo)
            loo_results.append({
                "Component": component, "Group": group, "Window": window,
                "Split_ID_left_out": row["Split_ID"],
                "Full_data_Spearman_rho": f"{full_rho:.8g}",
                "Leave_one_branch_out_Spearman_rho": f"{rho_loo:.8g}",
                "Direction_preserved": "YES" if rho_loo == 0 or full_rho == 0 or rho_loo * full_rho > 0 else "NO",
            })
    loo_summary = []
    for key, (selected, x, y, strata) in primary_test_data.items():
        component, group, window = key
        values = [float(r["Leave_one_branch_out_Spearman_rho"]) for r in loo_results
                  if (r["Component"], r["Group"], r["Window"]) == key]
        full_rho = spearman(x, y)
        loo_summary.append({
            "Component": component, "Group": group, "Window": window,
            "Branches_tested": len(selected), "Full_data_Spearman_rho": f"{full_rho:.8g}",
            "LOO_min_rho": f"{min(values):.8g}", "LOO_max_rho": f"{max(values):.8g}",
            "LOO_direction_preserved_fraction": f"{sum(v == 0 or full_rho == 0 or v * full_rho > 0 for v in values) / len(values):.8g}",
            "Interpretation": "branch_jackknife_influence_not_phylogenetic_independence_test",
        })
    write_tsv(outdir / "branch_event_mapping_audit.tsv", edge_audit,
              ["Component", "Scope", "Edge_ID", "Parent_node", "Child_node", "Descendant_tip_count",
               "Rate_tree_tip_count",
               "Mapped_Split_ID", "Mapping_status"])
    write_tsv(outdir / "primary_branch_association_tests.tsv", primary_results,
              ["Component", "Scope", "Group", "Window", "Target_event", "Branches_tested",
               "Branches_with_high_confidence_entry", "Spearman_rho", "Permutation_P",
               "FDR_PRIMARY_FAMILY", "Permutation_replicates", "Strata", "Interpretation"])
    write_tsv(outdir / "scope_sensitivity_tests.tsv", sensitivity_results,
              ["Component", "Scope", "Group", "Window", "Target_event", "Branches_tested",
               "Branches_with_high_confidence_entry", "Spearman_rho", "Permutation_P",
               "FDR_PRIMARY_FAMILY", "Permutation_replicates", "Strata", "Interpretation"])
    write_tsv(outdir / "secondary_retention_exit_tests.tsv", secondary_results,
              ["Component", "Scope", "Group", "Window", "Dynamic_class", "Target_event",
               "Branches_tested", "Branches_with_high_confidence_event", "Spearman_rho",
               "Permutation_P", "FDR_PRIMARY_SECONDARY_FAMILY", "Permutation_replicates",
               "Interpretation"])
    write_tsv(outdir / "primary_leave_one_branch_out.tsv", loo_results,
              ["Component", "Group", "Window", "Split_ID_left_out", "Full_data_Spearman_rho",
               "Leave_one_branch_out_Spearman_rho", "Direction_preserved"])
    write_tsv(outdir / "primary_leave_one_branch_out_summary.tsv", loo_summary,
              ["Component", "Group", "Window", "Branches_tested", "Full_data_Spearman_rho",
               "LOO_min_rho", "LOO_max_rho", "LOO_direction_preserved_fraction", "Interpretation"])
    write_tsv(outdir / "branch_level_inputs.tsv", branch_rows_out,
              ["Component", "Scope", "Group", "Window", "Target_event", "Split_ID",
               "Descendant_tips_from_root", "Branch_type", "Regime", "Reference_branch_length",
               "Log2_tree_scaled_relative_rate", "High_confidence_event_mass",
               "Event_mass_per_reference_branch_length", "Interpretation"])

    matched_edges = sum(r["Mapping_status"] == "MAPPED" for r in edge_audit)
    qc = [
        {"Metric": "Run_status", "Value": "PASS" if matched_edges else "REVIEW_REQUIRED"},
        {"Metric": "Rate_rows", "Value": len(rates)},
        {"Metric": "Rate_components", "Value": len(components)},
        {"Metric": "Rate_scopes", "Value": len(scopes)},
        {"Metric": "Event_rows", "Value": len(events)},
        {"Metric": "Unique_event_edges", "Value": len(edge_map)},
        {"Metric": "Mapped_event_edge_dataset_pairs", "Value": matched_edges},
        {"Metric": "Unmapped_event_edge_dataset_pairs", "Value": len(edge_audit) - matched_edges},
        {"Metric": "Primary_test_rows", "Value": len(primary_results)},
        {"Metric": "Primary_FDR_lt_0.05", "Value": sum(float(r["FDR_PRIMARY_FAMILY"]) < 0.05 for r in primary_results)},
        {"Metric": "Primary_FDR_lt_0.10", "Value": sum(float(r["FDR_PRIMARY_FAMILY"]) < 0.10 for r in primary_results)},
        {"Metric": "Interpretation", "Value": "high_confidence_F3_events_associated_with_spliceosome_protein_branch_rates; not causality or full transition-flux test"},
    ]
    write_tsv(outdir / "run_qc.tsv", qc, ["Metric", "Value"])
    if not matched_edges or not primary_results:
        raise RuntimeError("Insufficient mapped branches for final association test")


if __name__ == "__main__":
    main()
