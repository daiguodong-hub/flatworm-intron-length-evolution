#!/usr/bin/env python3
"""Prepare strict SF3B1 candidates and a node-labelled tree for ML ASR."""

import argparse
import csv
from pathlib import Path

from audit_priority_spliceosome_gene_trees import (
    all_nodes, assign, leaves, mrca, newick, parse_newick,
)


FOCAL = ("Cestoda", "Trematoda")


def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path = Path(path)
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def require_columns(rows, required, label):
    if not rows or not required.issubset(rows[0]):
        missing = sorted(required - (set(rows[0]) if rows else set()))
        raise ValueError(f"{label} is empty or missing columns: {missing}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineage-fixed", required=True)
    parser.add_argument("--parsimony-events", required=True)
    parser.add_argument("--functional-mapping", required=True)
    parser.add_argument("--dataset-manifest", required=True)
    parser.add_argument("--species-meta", required=True)
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()

    fixed = read_tsv(args.lineage_fixed)
    events = read_tsv(args.parsimony_events)
    domains = read_tsv(args.functional_mapping)
    datasets = read_tsv(args.dataset_manifest)
    meta = read_tsv(args.species_meta)
    require_columns(fixed, {"Component", "Orthogroup", "Alignment_column_1based",
                            "Anchor_species", "Anchor_position_1based",
                            "Cestoda_major_residue", "Trematoda_major_residue",
                            "Lineage_fixed_status"}, "lineage-fixed table")
    require_columns(events, {"Component", "Orthogroup", "Alignment_column_1based",
                             "Lineage", "Forced_stem_change_across_all_optimal_reconstructions",
                             "Timing_confidence"}, "parsimony-event table")
    require_columns(domains, {"Component", "Orthogroup", "Alignment_column_1based",
                              "Mapping_status", "Feature_class"}, "functional-mapping table")
    require_columns(datasets, {"Component", "Scope", "Status", "Alignment_FASTA",
                               "Pruned_species_tree"}, "dataset manifest")
    require_columns(meta, {"Species", "Group"}, "species metadata")

    selected = [r for r in datasets if r["Component"] == "SF3B1" and
                r["Scope"] == "PRIMARY" and r["Status"] == "PASS"]
    if len(selected) != 1:
        raise ValueError(f"Expected one PASS PRIMARY SF3B1 dataset; found {len(selected)}")
    dataset = selected[0]

    domain_keys = set()
    for row in domains:
        if row["Component"] != "SF3B1":
            continue
        status = row.get("Mapping_status", "")
        feature = row.get("Feature_class", "")
        if feature == "DOMAIN_SIGNATURE" and status.startswith("MATCHED"):
            domain_keys.add((row["Orthogroup"], row["Alignment_column_1based"]))

    event_by_key = {}
    for row in events:
        if row["Component"] != "SF3B1" or row["Lineage"] not in FOCAL:
            continue
        key = (row["Orthogroup"], row["Alignment_column_1based"], row["Lineage"])
        if key in event_by_key:
            raise ValueError(f"Duplicate parsimony event: {key}")
        event_by_key[key] = row

    strict = []
    for row in fixed:
        if row["Component"] != "SF3B1" or row["Lineage_fixed_status"] != "FIXED_DIFFERENCE":
            continue
        base_key = (row["Orthogroup"], row["Alignment_column_1based"])
        if base_key not in domain_keys:
            continue
        matching = []
        for lineage in FOCAL:
            event = event_by_key.get((*base_key, lineage))
            if event and event["Forced_stem_change_across_all_optimal_reconstructions"] == "YES" and \
                    event["Timing_confidence"] == "UNAMBIGUOUS":
                matching.append(lineage)
        if len(matching) > 1:
            raise ValueError(f"Candidate has two focal stem assignments: {base_key}")
        if not matching:
            continue
        strict.append({
            "Component": "SF3B1", "Orthogroup": row["Orthogroup"],
            "Alignment_column_1based": row["Alignment_column_1based"],
            "Anchor_species": row["Anchor_species"],
            "Anchor_position_1based": row["Anchor_position_1based"],
            "Cestoda_major_residue": row["Cestoda_major_residue"],
            "Trematoda_major_residue": row["Trematoda_major_residue"],
            "Parsimony_stem_lineage": matching[0],
            "Strict_selection_rule": "FIXED_DIFFERENCE+DOMAIN_SIGNATURE+UNAMBIGUOUS_FORCED_STEM_CHANGE",
        })
    strict.sort(key=lambda r: int(r["Alignment_column_1based"]))
    if not strict:
        raise ValueError("No strict SF3B1 candidates")
    if len({r["Alignment_column_1based"] for r in strict}) != len(strict):
        raise ValueError("Duplicate strict SF3B1 alignment columns")

    tree_path = Path(dataset["Pruned_species_tree"])
    tree = parse_newick(tree_path.read_text(encoding="utf-8-sig").strip())
    assign(tree)
    tips = {n.name for n in leaves(tree)}
    group_by_species = {r["Species"]: r["Group"] for r in meta}
    if len(group_by_species) != len(meta):
        raise ValueError("Duplicate species metadata")
    if tips - set(group_by_species):
        raise ValueError(f"Tree tips absent from metadata: {sorted(tips-set(group_by_species))}")

    internal = [n for n in all_nodes(tree) if n.children]
    for index, node in enumerate(internal, start=1):
        node.name = f"ASR_INTERNAL_{index:03d}"
    assign(tree)
    node_rows = []
    for lineage in FOCAL:
        focal = sorted(s for s in tips if group_by_species[s] == lineage)
        if len(focal) < 2:
            raise ValueError(f"Insufficient {lineage} species")
        node = mrca(tree, focal)
        if set(n.name for n in leaves(node)) != set(focal):
            raise ValueError(f"{lineage} is not monophyletic in the fixed species tree")
        node.name = f"{lineage}_MRCA"
        if node.parent is None:
            raise ValueError(f"{lineage} MRCA is the tree root")
        node_rows.append({
            "Lineage": lineage, "MRCA_node": node.name,
            "Parent_node": node.parent.name, "Species_n": len(focal),
            "Species": ";".join(focal),
        })
    names = [n.name for n in all_nodes(tree)]
    if any(not name for name in names) or len(names) != len(set(names)):
        raise ValueError("Node labels are empty or non-unique after naming")

    prefix = Path(args.out_prefix)
    write_tsv(str(prefix) + "_strict_candidates.tsv", strict, list(strict[0]))
    write_tsv(str(prefix) + "_node_map.tsv", node_rows, list(node_rows[0]))
    named_tree = Path(str(prefix) + "_named_species_tree.nwk")
    if named_tree.exists():
        raise FileExistsError(named_tree)
    named_tree.write_text(newick(tree), encoding="utf-8")
    write_tsv(str(prefix) + "_analysis_parameters.tsv", [
        {"Parameter": "Lineage_fixed", "Value": str(Path(args.lineage_fixed).resolve())},
        {"Parameter": "Parsimony_events", "Value": str(Path(args.parsimony_events).resolve())},
        {"Parameter": "Functional_mapping", "Value": str(Path(args.functional_mapping).resolve())},
        {"Parameter": "Alignment_FASTA", "Value": dataset["Alignment_FASTA"]},
        {"Parameter": "Original_species_tree", "Value": str(tree_path.resolve())},
        {"Parameter": "Strict_selection_rule", "Value": strict[0]["Strict_selection_rule"]},
    ], ["Parameter", "Value"])
    write_tsv(str(prefix) + "_preparation_run_qc.tsv", [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "Strict_candidates", "Value": len(strict)},
        {"Metric": "Named_tree_tips", "Value": len(tips)},
        {"Metric": "Named_internal_nodes", "Value": len(internal)},
        {"Metric": "Focal_lineages", "Value": len(node_rows)},
        {"Metric": "Alignment_FASTA", "Value": dataset["Alignment_FASTA"]},
    ], ["Metric", "Value"])
    print(f"PASS: {len(strict)} strict candidates; named tree with {len(tips)} tips")


if __name__ == "__main__":
    main()
