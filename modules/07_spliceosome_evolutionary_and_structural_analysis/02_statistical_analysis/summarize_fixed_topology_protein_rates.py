#!/usr/bin/env python3
"""Map fixed-topology protein branch lengths to lineage regimes.

The primary metric is a tree-scaled branch-rate ratio:

    (protein branch / total protein tree length)
    ------------------------------------------------
    (reference branch / total reference tree length)

This removes each protein's overall rate scale before comparing Cestoda and
Trematoda stems/crowns.  It is a relative-rate screen against the OrthoFinder
species-tree branch lengths, not a time-calibrated substitution rate.
"""

import argparse
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

from audit_priority_spliceosome_gene_trees import (
    all_nodes,
    assign,
    leaves,
    parse_newick,
    read_tsv,
    write_tsv,
)


FOCAL = ("Cestoda", "Trematoda")
VALID_FIT_STATUS = {"PASS", "REUSED_COMPLETE"}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model-fits", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--output-prefix", required=True)
    p.add_argument("--minimum-reference-branch", type=float, default=1e-10)
    p.add_argument("--expected-datasets", type=int, default=16)
    return p.parse_args()


def canonical_split(side, all_tips):
    side = frozenset(side)
    other = frozenset(all_tips - set(side))
    if len(side) < len(other):
        return side
    if len(other) < len(side):
        return other
    return min(side, other, key=lambda x: tuple(sorted(x)))


def edge_lengths(root):
    """Return unrooted bipartition -> length, joining the two root halves."""
    assign(root)
    all_tips = {x.name for x in leaves(root)}
    result = defaultdict(float)
    multiplicity = Counter()
    for node in all_nodes(root):
        if node.parent is None:
            continue
        side = {x.name for x in leaves(node)}
        key = canonical_split(side, all_tips)
        result[key] += max(float(node.length), 0.0)
        multiplicity[key] += 1
    return dict(result), dict(multiplicity), all_tips


def reference_edges(root, species_group):
    """Create rooted regime annotations and unrooted split keys."""
    assign(root)
    all_tips = {x.name for x in leaves(root)}
    group_tips = {
        group: {tip for tip in all_tips if species_group.get(tip) == group}
        for group in FOCAL
    }
    rows = []
    seen = {}
    for node in all_nodes(root):
        if node.parent is None:
            continue
        descendants = {x.name for x in leaves(node)}
        split = canonical_split(descendants, all_tips)
        branch_type = "TERMINAL" if len(descendants) == 1 else "INTERNAL"
        regime = "OTHER"
        for group in FOCAL:
            targets = group_tips[group]
            if len(targets) >= 2 and descendants == targets:
                regime = group.upper() + "_STEM"
                break
            if descendants and descendants < targets:
                regime = group.upper() + "_CROWN"
                break
        record = {
            "split": split,
            "descendants": descendants,
            "regime": regime,
            "branch_type": branch_type,
            "reference_length": max(float(node.length), 0.0),
        }
        if split in seen:
            # A bifurcating root represents one unrooted edge as two halves.
            previous = seen[split]
            previous["reference_length"] += record["reference_length"]
            if previous["regime"] == "OTHER" and record["regime"] != "OTHER":
                previous["regime"] = record["regime"]
                previous["descendants"] = record["descendants"]
                previous["branch_type"] = record["branch_type"]
        else:
            seen[split] = record
            rows.append(record)
    return rows, all_tips


def quantile(values, probability):
    values = sorted(values)
    if not values:
        return None
    if len(values) == 1:
        return values[0]
    position = (len(values) - 1) * probability
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return values[lower]
    return values[lower] * (upper - position) + values[upper] * (position - lower)


def fmt(value):
    if value is None or not math.isfinite(value):
        return "NA"
    return f"{value:.10g}"


def summarize(values):
    values = [x for x in values if x is not None and math.isfinite(x)]
    if not values:
        return {"N": 0, "Mean": "NA", "Median": "NA", "Q1": "NA", "Q3": "NA", "Minimum": "NA", "Maximum": "NA"}
    return {
        "N": len(values),
        "Mean": fmt(statistics.fmean(values)),
        "Median": fmt(statistics.median(values)),
        "Q1": fmt(quantile(values, 0.25)),
        "Q3": fmt(quantile(values, 0.75)),
        "Minimum": fmt(min(values)),
        "Maximum": fmt(max(values)),
    }


def split_id(split):
    return ";".join(sorted(split))


def main():
    a = parse_args()
    fits_path = Path(a.model_fits).expanduser().resolve()
    outdir = Path(a.output_dir).expanduser().resolve()
    prefix = Path(a.output_prefix).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    meta = read_tsv(a.species_meta)
    if not meta or not {"Species", "Group"}.issubset(meta[0]):
        raise RuntimeError("Species metadata requires Species and Group columns")
    species_group = {r["Species"]: r["Group"] for r in meta}
    fits = [r for r in read_tsv(fits_path) if r.get("Status") in VALID_FIT_STATUS]
    if len(fits) != a.expected_datasets:
        raise RuntimeError(
            f"Expected {a.expected_datasets} complete model fits; found {len(fits)}"
        )

    branch_rows = []
    conflicts = []
    print(f"[1/4] Mapping branches for {len(fits)} fixed-topology trees", file=sys.stderr, flush=True)
    for fit in fits:
        component = fit["Component"]
        scope = fit["Scope"]
        orthogroup = fit["Orthogroup"]
        reference_path = Path(fit["Fixed_input_tree"])
        protein_path = Path(fit["Optimized_tree"])
        if not reference_path.is_file() or not protein_path.is_file():
            conflicts.append({"Component": component, "Scope": scope, "Split_ID": "NA", "Reason": "MISSING_TREE", "Detail": f"reference={reference_path};protein={protein_path}"})
            continue
        reference_root = parse_newick(reference_path.read_text(encoding="utf-8-sig").strip())
        protein_root = parse_newick(protein_path.read_text(encoding="utf-8-sig").strip())
        reference, ref_tips = reference_edges(reference_root, species_group)
        protein_lengths, protein_multiplicity, protein_tips = edge_lengths(protein_root)
        if ref_tips != protein_tips:
            conflicts.append({"Component": component, "Scope": scope, "Split_ID": "NA", "Reason": "TREE_TIP_MISMATCH", "Detail": f"reference_only={sorted(ref_tips-protein_tips)};protein_only={sorted(protein_tips-ref_tips)}"})
            continue
        reference_splits = {r["split"] for r in reference}
        if reference_splits != set(protein_lengths):
            conflicts.append({"Component": component, "Scope": scope, "Split_ID": "NA", "Reason": "TOPOLOGY_SPLIT_MISMATCH", "Detail": f"reference_only={len(reference_splits-set(protein_lengths))};protein_only={len(set(protein_lengths)-reference_splits)}"})
            continue
        total_reference = sum(r["reference_length"] for r in reference)
        total_protein = sum(protein_lengths.values())
        if total_reference <= 0 or total_protein <= 0:
            conflicts.append({"Component": component, "Scope": scope, "Split_ID": "NA", "Reason": "ZERO_TREE_LENGTH", "Detail": f"reference={total_reference};protein={total_protein}"})
            continue
        for record in reference:
            split = record["split"]
            ref_length = record["reference_length"]
            protein_length = protein_lengths[split]
            raw_ratio = None
            scaled_ratio = None
            log2_scaled = None
            callable_rate = ref_length > a.minimum_reference_branch and protein_length > 0
            if callable_rate:
                raw_ratio = protein_length / ref_length
                scaled_ratio = (protein_length / total_protein) / (ref_length / total_reference)
                log2_scaled = math.log2(scaled_ratio)
            branch_rows.append({
                "Component": component,
                "Orthogroup": orthogroup,
                "Scope": scope,
                "Model": fit["Model_selected"],
                "Split_ID": split_id(split),
                "Descendant_tips_from_root": ";".join(sorted(record["descendants"])),
                "Regime": record["regime"],
                "Branch_type": record["branch_type"],
                "Protein_branch_length": fmt(protein_length),
                "Protein_tree_length": fmt(total_protein),
                "Reference_branch_length": fmt(ref_length),
                "Reference_tree_length": fmt(total_reference),
                "Raw_protein_to_reference_ratio": fmt(raw_ratio),
                "Tree_scaled_relative_rate": fmt(scaled_ratio),
                "Log2_tree_scaled_relative_rate": fmt(log2_scaled),
                "Protein_split_multiplicity": protein_multiplicity.get(split, 0),
                "Rate_callable": "YES" if callable_rate else "NO",
            })

    write_tsv(str(prefix) + "_branch_rates.tsv", branch_rows, [
        "Component", "Orthogroup", "Scope", "Model", "Split_ID",
        "Descendant_tips_from_root", "Regime", "Branch_type",
        "Protein_branch_length", "Protein_tree_length", "Reference_branch_length",
        "Reference_tree_length", "Raw_protein_to_reference_ratio",
        "Tree_scaled_relative_rate", "Log2_tree_scaled_relative_rate",
        "Protein_split_multiplicity", "Rate_callable",
    ])
    print("[2/4] Summarizing stem and crown regimes", file=sys.stderr, flush=True)
    grouped = defaultdict(list)
    for row in branch_rows:
        if row["Rate_callable"] != "YES":
            continue
        value = float(row["Log2_tree_scaled_relative_rate"])
        grouped[(row["Component"], row["Orthogroup"], row["Scope"], row["Regime"], row["Branch_type"])].append(value)
        grouped[(row["Component"], row["Orthogroup"], row["Scope"], row["Regime"], "ALL")].append(value)
    summary_rows = []
    for key, values in sorted(grouped.items()):
        component, orthogroup, scope, regime, branch_type = key
        stats = summarize(values)
        summary_rows.append({
            "Component": component, "Orthogroup": orthogroup, "Scope": scope,
            "Regime": regime, "Branch_type": branch_type, **stats,
        })
    write_tsv(str(prefix) + "_regime_summary.tsv", summary_rows, [
        "Component", "Orthogroup", "Scope", "Regime", "Branch_type",
        "N", "Mean", "Median", "Q1", "Q3", "Minimum", "Maximum",
    ])

    summary_index = {
        (r["Component"], r["Scope"], r["Regime"], r["Branch_type"]): r
        for r in summary_rows
    }
    contrast_rows = []
    for fit in fits:
        component, scope, og = fit["Component"], fit["Scope"], fit["Orthogroup"]
        for contrast_type, left_regime, right_regime, branch_type in (
            ("STEM", "CESTODA_STEM", "TREMATODA_STEM", "ALL"),
            ("CROWN_ALL", "CESTODA_CROWN", "TREMATODA_CROWN", "ALL"),
            ("CROWN_INTERNAL", "CESTODA_CROWN", "TREMATODA_CROWN", "INTERNAL"),
            ("CROWN_TERMINAL", "CESTODA_CROWN", "TREMATODA_CROWN", "TERMINAL"),
        ):
            left = summary_index.get((component, scope, left_regime, branch_type))
            right = summary_index.get((component, scope, right_regime, branch_type))
            left_value = float(left["Median"]) if left and left["Median"] != "NA" else None
            right_value = float(right["Median"]) if right and right["Median"] != "NA" else None
            effect = left_value - right_value if left_value is not None and right_value is not None else None
            contrast_rows.append({
                "Component": component, "Orthogroup": og, "Scope": scope,
                "Contrast": contrast_type,
                "Cestoda_median_log2_relative_rate": fmt(left_value),
                "Trematoda_median_log2_relative_rate": fmt(right_value),
                "Cestoda_minus_Trematoda": fmt(effect),
                "Direction": "CESTODA_FASTER" if effect is not None and effect > 0 else ("TREMATODA_FASTER" if effect is not None and effect < 0 else "NO_DIFFERENCE_OR_NA"),
            })
    write_tsv(str(prefix) + "_lineage_contrasts.tsv", contrast_rows, [
        "Component", "Orthogroup", "Scope", "Contrast",
        "Cestoda_median_log2_relative_rate", "Trematoda_median_log2_relative_rate",
        "Cestoda_minus_Trematoda", "Direction",
    ])

    print("[3/4] Checking four-scope robustness", file=sys.stderr, flush=True)
    by_contrast = defaultdict(list)
    for row in contrast_rows:
        if row["Cestoda_minus_Trematoda"] != "NA":
            by_contrast[(row["Component"], row["Orthogroup"], row["Contrast"])].append(row)
    robustness = []
    for key, rows in sorted(by_contrast.items()):
        component, og, contrast = key
        effects = [float(r["Cestoda_minus_Trematoda"]) for r in rows]
        primary = next((float(r["Cestoda_minus_Trematoda"]) for r in rows if r["Scope"] == "PRIMARY"), None)
        signs = {1 if x > 0 else -1 if x < 0 else 0 for x in effects}
        robustness.append({
            "Component": component,
            "Orthogroup": og,
            "Contrast": contrast,
            "Scopes_available": len(rows),
            "Primary_effect": fmt(primary),
            "Minimum_effect": fmt(min(effects)),
            "Maximum_effect": fmt(max(effects)),
            "Same_direction_all_scopes": "YES" if len(signs) == 1 and 0 not in signs else "NO",
            "Consensus_direction": "CESTODA_FASTER" if signs == {1} else ("TREMATODA_FASTER" if signs == {-1} else "MIXED"),
        })
    write_tsv(str(prefix) + "_robustness_summary.tsv", robustness, [
        "Component", "Orthogroup", "Contrast", "Scopes_available",
        "Primary_effect", "Minimum_effect", "Maximum_effect",
        "Same_direction_all_scopes", "Consensus_direction",
    ])
    write_tsv(str(prefix) + "_conflicts.tsv", conflicts, [
        "Component", "Scope", "Split_ID", "Reason", "Detail",
    ])
    write_tsv(str(prefix) + "_analysis_parameters.tsv", [
        {"Parameter": "Primary_metric", "Value": "log2[(protein branch / total protein tree length) / (reference branch / total reference tree length)]"},
        {"Parameter": "Reference", "Value": "matching branch of the pruned 50-species OrthoFinder tree"},
        {"Parameter": "Stem_definition", "Value": "edge whose rooted descendant set equals all retained members of the focal group"},
        {"Parameter": "Crown_definition", "Value": "edges strictly nested within the focal-group stem"},
        {"Parameter": "Root_handling", "Value": "two halves of a bifurcating root are combined as one unrooted split"},
        {"Parameter": "Minimum_reference_branch", "Value": a.minimum_reference_branch},
        {"Parameter": "Interpretation_limit", "Value": "relative acceleration screen; reference tree is not a time-calibrated chronogram"},
    ], ["Parameter", "Value"])

    complete_datasets = len({(r["Component"], r["Scope"]) for r in branch_rows})
    callable_rows = sum(r["Rate_callable"] == "YES" for r in branch_rows)
    stem_rows = sum(r["Regime"].endswith("_STEM") for r in branch_rows)
    robust_rows = sum(r["Same_direction_all_scopes"] == "YES" for r in robustness)
    status = "PASS" if complete_datasets == len(fits) and not conflicts else "FAILED"
    run_rows = [
        {"Metric": "Input_model_fits", "Value": len(fits)},
        {"Metric": "Datasets_mapped", "Value": complete_datasets},
        {"Metric": "Branch_rows", "Value": len(branch_rows)},
        {"Metric": "Rate_callable_branch_rows", "Value": callable_rows},
        {"Metric": "Focal_stem_rows", "Value": stem_rows},
        {"Metric": "Lineage_contrasts", "Value": len(contrast_rows)},
        {"Metric": "Contrasts_same_direction_all_scopes", "Value": robust_rows},
        {"Metric": "Conflict_rows", "Value": len(conflicts)},
        {"Metric": "Run_status", "Value": status},
    ]
    write_tsv(str(prefix) + "_run_qc.tsv", run_rows, ["Metric", "Value"])
    print("[4/4] Complete", file=sys.stderr, flush=True)
    for row in run_rows:
        print(f"{row['Metric']}\t{row['Value']}", file=sys.stderr)
    if status != "PASS":
        raise RuntimeError("Branch-rate mapping failed; inspect conflicts")


if __name__ == "__main__":
    main()
