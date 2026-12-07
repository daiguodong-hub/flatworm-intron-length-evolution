#!/usr/bin/env python3
"""Map strict SF3B1 candidates to human coordinates and ML ancestral states."""

import argparse
import csv
from pathlib import Path

from audit_priority_spliceosome_gene_trees import assign, all_nodes, leaves, mrca, parse_newick


AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_tsv(path, comments=False):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        if comments:
            lines = (line for line in handle if not line.startswith("#"))
            return list(csv.DictReader(lines, delimiter="\t"))
        return list(csv.DictReader(handle, delimiter="\t"))


def fasta(path):
    records, name, seq = {}, None, []
    with Path(path).open(encoding="utf-8-sig") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(seq).upper()
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        records[name] = "".join(seq).upper()
    return records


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


def posterior(row, residue):
    value = row.get(f"p_{residue}", "")
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def fmt(value):
    return "NA" if value != value else f"{value:.6f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict-candidates", required=True)
    parser.add_argument("--node-map", required=True)
    parser.add_argument("--human-alignment", required=True)
    parser.add_argument("--human-label", default="O75533_HUMAN_SF3B1")
    parser.add_argument("--human-features", required=True)
    parser.add_argument("--ml-state", required=True)
    parser.add_argument("--ml-tree", required=True)
    parser.add_argument("--species-meta", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--posterior-threshold", type=float, default=0.80)
    parser.add_argument("--iqtree-model", default="LG+F+G4")
    args = parser.parse_args()

    candidates = read_tsv(args.strict_candidates)
    nodes = read_tsv(args.node_map)
    features = read_tsv(args.human_features)
    states = read_tsv(args.ml_state, comments=True)
    meta = read_tsv(args.species_meta)
    if not candidates or not nodes or not features or not states:
        raise ValueError("One or more required inputs are empty")
    alignment = fasta(args.human_alignment)
    if args.human_label not in alignment:
        raise ValueError(f"Human label absent from augmented alignment: {args.human_label}")
    lengths = {len(seq) for seq in alignment.values()}
    if len(lengths) != 1:
        raise ValueError("Augmented alignment contains unequal sequence lengths")
    human = alignment[args.human_label]

    human_position, count = {}, 0
    for col, residue in enumerate(human, start=1):
        if residue in AA:
            count += 1
            human_position[col] = (count, residue)
    if count != 1304:
        raise ValueError(f"Expected human SF3B1 length 1304; observed {count}")

    anchor_column_maps = {}
    for species in sorted({r["Anchor_species"] for r in candidates}):
        if species not in alignment:
            raise ValueError(f"Anchor species absent from augmented alignment: {species}")
        position_to_column, anchor_position = {}, 0
        for augmented_column, residue in enumerate(alignment[species], start=1):
            if residue in AA:
                anchor_position += 1
                position_to_column[anchor_position] = augmented_column
        anchor_column_maps[species] = position_to_column

    state_index = {}
    for row in states:
        key = (row.get("Node", ""), int(row.get("Site", 0)))
        if key in state_index:
            raise ValueError(f"Duplicate IQ-TREE state row: {key}")
        state_index[key] = row
    node_by_lineage = {row["Lineage"]: row for row in nodes}

    ml_tree = parse_newick(Path(args.ml_tree).read_text(encoding="utf-8-sig").strip())
    assign(ml_tree)
    tree_tips = {node.name for node in leaves(ml_tree)}
    group_by_species = {row["Species"]: row["Group"] for row in meta}
    if len(group_by_species) != len(meta) or tree_tips - set(group_by_species):
        raise ValueError("ML tree/species metadata mismatch")
    tree_nodes = {node.name: node for node in all_nodes(ml_tree)}
    for lineage, node_info in node_by_lineage.items():
        focal_species = sorted(s for s in tree_tips if group_by_species[s] == lineage)
        focal_mrca = mrca(ml_tree, focal_species)
        if focal_mrca.name != node_info["MRCA_node"]:
            raise ValueError(
                f"ML tree node identity mismatch for {lineage}: "
                f"expected {node_info['MRCA_node']}, observed MRCA {focal_mrca.name}"
            )
        if focal_mrca.parent is None or focal_mrca.parent.name != node_info["Parent_node"]:
            observed = "ROOT" if focal_mrca.parent is None else focal_mrca.parent.name
            raise ValueError(
                f"ML tree parent identity mismatch for {lineage}: "
                f"expected {node_info['Parent_node']}, observed {observed}"
            )
        if node_info["MRCA_node"] not in tree_nodes or node_info["Parent_node"] not in tree_nodes:
            raise ValueError(f"Named nodes absent from ML tree for {lineage}")

    exact_features = [r for r in features if r["Coordinate_type"] == "SITE"]
    region_features = [r for r in features if r["Coordinate_type"] == "REGION"]
    mapped_rows, ml_rows = [], []
    for candidate in candidates:
        col = int(candidate["Alignment_column_1based"])
        anchor_species = candidate["Anchor_species"]
        anchor_position = int(candidate["Anchor_position_1based"])
        augmented_column = anchor_column_maps[anchor_species].get(anchor_position)
        if augmented_column is None:
            raise ValueError(
                f"Anchor position absent from augmented alignment: "
                f"{anchor_species} {anchor_position}"
            )
        mapped = human_position.get(augmented_column)
        if mapped:
            hpos, hres = mapped
            nearest = min(exact_features,
                          key=lambda r: abs(hpos - int(r["Start_1based"])))
            distance = abs(hpos - int(nearest["Start_1based"]))
            containing = [r for r in region_features
                          if int(r["Start_1based"]) <= hpos <= int(r["End_1based"])]
            mapped_rows.append({
                **candidate, "Human_UniProt": "O75533", "Human_position_1based": hpos,
                "Human_residue": hres, "Human_mapping_status": "MAPPED",
                "Augmented_alignment_column_1based": augmented_column,
                "Nearest_curated_site": nearest["Feature_ID"],
                "Nearest_curated_site_position": nearest["Start_1based"],
                "Nearest_curated_site_distance_aa": distance,
                "Within_5aa_curated_site": "YES" if distance <= 5 else "NO",
                "Within_10aa_curated_site": "YES" if distance <= 10 else "NO",
                "Within_20aa_curated_site": "YES" if distance <= 20 else "NO",
                "Curated_regions": ";".join(r["Feature_ID"] for r in containing) or "NONE",
                "Structural_mapping_limit": "linear-sequence proximity; not a 3D contact distance",
            })
        else:
            mapped_rows.append({
                **candidate, "Human_UniProt": "O75533", "Human_position_1based": "NA",
                "Human_residue": "NA", "Human_mapping_status": "HUMAN_GAP_AT_ALIGNMENT_COLUMN",
                "Augmented_alignment_column_1based": augmented_column,
                "Nearest_curated_site": "NA", "Nearest_curated_site_position": "NA",
                "Nearest_curated_site_distance_aa": "NA", "Within_5aa_curated_site": "NA",
                "Within_10aa_curated_site": "NA", "Within_20aa_curated_site": "NA",
                "Curated_regions": "NA",
                "Structural_mapping_limit": "unmapped to human canonical sequence",
            })

        lineage = candidate["Parsimony_stem_lineage"]
        node_info = node_by_lineage[lineage]
        child = state_index.get((node_info["MRCA_node"], col))
        parent = state_index.get((node_info["Parent_node"], col))
        if child is None or parent is None:
            raise ValueError(f"Missing ML state for {lineage} column {col}")
        child_state, parent_state = child["State"], parent["State"]
        child_pp = posterior(child, child_state)
        parent_pp = posterior(parent, parent_state)
        lineage_residue = candidate[f"{lineage}_major_residue"]
        ml_change = child_state != parent_state
        ml_rows.append({
            **candidate, "MRCA_node": node_info["MRCA_node"],
            "Parent_node": node_info["Parent_node"],
            "ML_parent_state": parent_state,
            "ML_parent_state_posterior": fmt(parent_pp),
            "ML_lineage_MRCA_state": child_state,
            "ML_lineage_MRCA_state_posterior": fmt(child_pp),
            "Expected_lineage_fixed_residue": lineage_residue,
            "ML_stem_change": "YES" if ml_change else "NO",
            "ML_MRCA_matches_fixed_residue": "YES" if child_state == lineage_residue else "NO",
            "ML_high_confidence_stem_change": "YES" if ml_change and
            child_state == lineage_residue and child_pp >= args.posterior_threshold and
            parent_pp >= args.posterior_threshold else "NO",
            "Parsimony_ML_concordance": "CONCORDANT" if ml_change and
            child_state == lineage_residue else "DISCORDANT_OR_UNRESOLVED",
        })

    joined = []
    map_by_col = {r["Alignment_column_1based"]: r for r in mapped_rows}
    for row in ml_rows:
        h = map_by_col[row["Alignment_column_1based"]]
        high = row["ML_high_confidence_stem_change"] == "YES"
        close = h["Within_20aa_curated_site"] == "YES"
        joined.append({
            **row,
            **{k: v for k, v in h.items() if k not in row},
            "Evidence_priority": ("TIER1_ML_AND_CURATED_PROXIMITY" if high and close else
                                  "TIER2_ML_SUPPORTED" if high else
                                  "TIER3_REQUIRES_CAUTION"),
            "Interpretation_limit": "candidate prioritization; not evidence that the substitution caused intron-length peaks",
        })

    prefix = Path(args.out_prefix)
    write_tsv(str(prefix) + "_human_coordinate_mapping.tsv", mapped_rows,
              list(mapped_rows[0]))
    write_tsv(str(prefix) + "_ml_ancestral_validation.tsv", ml_rows, list(ml_rows[0]))
    write_tsv(str(prefix) + "_integrated_candidates.tsv", joined, list(joined[0]))
    summary = []
    for lineage in ("Cestoda", "Trematoda", "ALL"):
        selected = joined if lineage == "ALL" else [r for r in joined if r["Parsimony_stem_lineage"] == lineage]
        summary.append({
            "Lineage": lineage, "Strict_candidates": len(selected),
            "Human_mapped": sum(r["Human_mapping_status"] == "MAPPED" for r in selected),
            "ML_high_confidence_stem_changes": sum(r["ML_high_confidence_stem_change"] == "YES" for r in selected),
            "Within_20aa_curated_site": sum(r["Within_20aa_curated_site"] == "YES" for r in selected),
            "Tier1_candidates": sum(r["Evidence_priority"] == "TIER1_ML_AND_CURATED_PROXIMITY" for r in selected),
        })
    write_tsv(str(prefix) + "_summary.tsv", summary, list(summary[0]))
    write_tsv(str(prefix) + "_analysis_parameters.tsv", [
        {"Parameter": "Strict_candidates", "Value": str(Path(args.strict_candidates).resolve())},
        {"Parameter": "Node_map", "Value": str(Path(args.node_map).resolve())},
        {"Parameter": "Human_alignment", "Value": str(Path(args.human_alignment).resolve())},
        {"Parameter": "Human_UniProt_accession", "Value": "O75533"},
        {"Parameter": "Human_curated_features", "Value": str(Path(args.human_features).resolve())},
        {"Parameter": "IQ_TREE_state", "Value": str(Path(args.ml_state).resolve())},
        {"Parameter": "IQ_TREE_tree", "Value": str(Path(args.ml_tree).resolve())},
        {"Parameter": "Species_metadata", "Value": str(Path(args.species_meta).resolve())},
        {"Parameter": "IQ_TREE_model", "Value": args.iqtree_model},
        {"Parameter": "ML_posterior_threshold", "Value": args.posterior_threshold},
        {"Parameter": "Proximity_definition", "Value": "linear sequence distance to curated human SF3B1 sites"},
        {"Parameter": "Coordinate_mapping", "Value": "candidate anchor species/protein position to augmented MSA column to human O75533 position"},
    ], ["Parameter", "Value"])
    failures = []
    if len(joined) != len(candidates):
        failures.append("candidate_count_mismatch")
    if not all(r["Human_mapping_status"] == "MAPPED" for r in joined):
        failures.append("human_gap_candidates_present")
    write_tsv(str(prefix) + "_run_qc.tsv", [
        {"Metric": "Run_status", "Value": "PASS" if not failures else "REVIEW_REQUIRED"},
        {"Metric": "Strict_candidates", "Value": len(candidates)},
        {"Metric": "Human_sequence_length", "Value": count},
        {"Metric": "Human_mapped_candidates", "Value": sum(r["Human_mapping_status"] == "MAPPED" for r in joined)},
        {"Metric": "ML_high_confidence_stem_changes", "Value": sum(r["ML_high_confidence_stem_change"] == "YES" for r in joined)},
        {"Metric": "Tier1_candidates", "Value": sum(r["Evidence_priority"] == "TIER1_ML_AND_CURATED_PROXIMITY" for r in joined)},
        {"Metric": "ML_tree_focal_node_identity", "Value": "PASS"},
        {"Metric": "QC_failures", "Value": ";".join(failures) or "NONE"},
        {"Metric": "Interpretation", "Value": "candidate prioritization only; no causal coevolution claim"},
    ], ["Metric", "Value"])
    print(f"Completed {len(joined)} candidates; QC={'PASS' if not failures else 'REVIEW_REQUIRED'}")


if __name__ == "__main__":
    main()
