#!/usr/bin/env python3
"""Audit SF3B1 lineage residues, domain mappings, and phylogenetic timing.

This is a descriptive, minimum-change ancestral reconstruction.  It does not
test residue/peak coevolution and it does not infer molecular function from an
InterPro domain overlap alone.
"""

import argparse
import csv
from collections import Counter
from pathlib import Path

from audit_priority_spliceosome_gene_trees import all_nodes, assign, leaves, mrca, parse_newick
from screen_spliceosome_lineage_residues import fasta


AA = set("ACDEFGHIKLMNPQRSTVWY")
FOCAL = ("Cestoda", "Trematoda")


def read_tsv(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path = Path(path)
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sankoff_global_sets(root, states):
    """Return globally optimal marginal state sets under equal-cost parsimony."""
    alphabet = sorted(AA)
    inf = 10 ** 9
    post = {}

    def upward(node):
        if not node.children:
            observed = states.get(node.name)
            post[node] = {aa: (0 if observed not in AA or aa == observed else inf)
                          for aa in alphabet}
            return
        for child in node.children:
            upward(child)
        post[node] = {}
        for aa in alphabet:
            post[node][aa] = sum(min(post[child][bb] + (aa != bb)
                                     for bb in alphabet)
                                 for child in node.children)

    upward(root)
    outside = {root: {aa: 0 for aa in alphabet}}

    def downward(node):
        for child in node.children:
            siblings = [x for x in node.children if x is not child]
            outside[child] = {}
            for child_state in alphabet:
                outside[child][child_state] = min(
                    outside[node][parent_state] + (parent_state != child_state) +
                    sum(min(post[sib][bb] + (parent_state != bb) for bb in alphabet)
                        for sib in siblings)
                    for parent_state in alphabet
                )
            downward(child)

    downward(root)
    optimum = min(post[root].values())
    possible = {}
    for node in all_nodes(root):
        possible[node] = {aa for aa in alphabet
                          if post[node][aa] + outside[node][aa] == optimum}
        if not possible[node]:
            raise RuntimeError("Empty globally optimal ancestral state set")
    return possible, optimum


def set_text(values):
    return "/".join(sorted(values))


def exact_group_summary(column, alignment, species, group_map):
    callable_residues = [alignment[s][column] for s in species
                         if s in alignment and alignment[s][column] in AA]
    counts = Counter(callable_residues)
    top, top_n = counts.most_common(1)[0] if counts else ("NA", 0)
    return {
        "Species_total": len(species),
        "Callable": len(callable_residues),
        "Occupancy": len(callable_residues) / len(species) if species else 0.0,
        "Major_residue": top,
        "Major_fraction": top_n / len(callable_residues) if callable_residues else 0.0,
        "Residue_counts": ";".join(f"{aa}:{counts[aa]}" for aa in sorted(counts)),
        "Exactly_fixed": bool(callable_residues and len(counts) == 1),
    }


def domain_rows_for(candidate, mappings):
    keys = (candidate["Component"], candidate["Orthogroup"],
            candidate["Scope"], candidate["Alignment_column_1based"])
    return [row for row in mappings if
            (row.get("Component"), row.get("Orthogroup"), row.get("Scope"),
             row.get("Alignment_column_1based")) == keys]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--dataset-manifest", required=True)
    parser.add_argument("--species-meta", required=True)
    parser.add_argument("--domain-mapping", required=True)
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()

    candidates_all = read_tsv(args.candidates)
    required_candidate = {"Component", "Orthogroup", "Scope", "Alignment_column_1based",
                          "Cestoda_major_residue", "Trematoda_major_residue",
                          "Anchor_species", "Anchor_position_1based"}
    if not candidates_all or not required_candidate.issubset(candidates_all[0]):
        raise ValueError("Candidate table is empty or missing required columns")
    candidates = [r for r in candidates_all
                  if r["Component"] == "SF3B1" and r["Scope"] == "PRIMARY"]
    if not candidates:
        raise ValueError("No PRIMARY SF3B1 concordant candidates")
    candidate_keys = [(r["Orthogroup"], r["Alignment_column_1based"]) for r in candidates]
    if len(candidate_keys) != len(set(candidate_keys)):
        raise ValueError("Duplicate PRIMARY SF3B1 candidate columns")

    datasets = read_tsv(args.dataset_manifest)
    selected = [r for r in datasets if r.get("Component") == "SF3B1" and
                r.get("Scope") == "PRIMARY" and r.get("Status") == "PASS"]
    if len(selected) != 1:
        raise ValueError(f"Expected one PASS PRIMARY SF3B1 dataset; found {len(selected)}")
    dataset = selected[0]
    alignment = fasta(dataset["Alignment_FASTA"])
    if not alignment or len({len(x) for x in alignment.values()}) != 1:
        raise ValueError("Invalid or unequal-length SF3B1 alignment")
    tree = parse_newick(Path(dataset["Pruned_species_tree"]).read_text(
        encoding="utf-8-sig").strip())
    assign(tree)
    tree_tips = {node.name for node in leaves(tree)}
    if tree_tips != set(alignment):
        raise ValueError("SF3B1 alignment and pruned species tree tips differ")

    meta = read_tsv(args.species_meta)
    if not meta or not {"Species", "Group"}.issubset(meta[0]):
        raise ValueError("Species metadata lacks Species/Group")
    groups = {r["Species"]: r["Group"] for r in meta}
    if len(groups) != len(meta):
        raise ValueError("Duplicate species metadata")
    if set(alignment) - set(groups):
        raise ValueError("Alignment contains species absent from metadata")
    focal_species = {group: sorted(s for s in alignment if groups[s] == group)
                     for group in FOCAL}
    if any(len(focal_species[g]) < 2 for g in FOCAL):
        raise ValueError("Insufficient focal species for MRCA reconstruction")
    focal_nodes = {group: mrca(tree, focal_species[group]) for group in FOCAL}
    mappings = read_tsv(args.domain_mapping)
    required_mapping = {"Component", "Orthogroup", "Scope", "Alignment_column_1based",
                        "Reference_role", "Mapping_status", "Feature_class"}
    if not mappings or not required_mapping.issubset(mappings[0]):
        raise ValueError("Domain mapping table is empty or missing required columns")

    fixed_rows, timing_rows, function_rows = [], [], []
    for candidate in candidates:
        column = int(candidate["Alignment_column_1based"]) - 1
        if not 0 <= column < len(next(iter(alignment.values()))):
            raise ValueError(f"Candidate column outside alignment: {column + 1}")
        summaries = {g: exact_group_summary(column, alignment, focal_species[g], groups)
                     for g in FOCAL}
        c, t = summaries["Cestoda"], summaries["Trematoda"]
        status = (
            "FIXED_DIFFERENCE" if c["Exactly_fixed"] and t["Exactly_fixed"] and
            c["Major_residue"] != t["Major_residue"] else
            "HIGH_FREQUENCY_DIFFERENCE" if c["Major_residue"] != t["Major_residue"] and
            c["Major_fraction"] >= 0.9 and t["Major_fraction"] >= 0.9 else
            "POLYMORPHIC_DIFFERENCE"
        )
        shared = {
            "Component": "SF3B1", "Orthogroup": candidate["Orthogroup"],
            "Alignment_column_1based": column + 1,
            "Anchor_species": candidate["Anchor_species"],
            "Anchor_position_1based": candidate["Anchor_position_1based"],
        }
        fixed_rows.append({
            **shared, "Cestoda_species": c["Species_total"],
            "Cestoda_callable": c["Callable"], "Cestoda_occupancy": f"{c['Occupancy']:.6f}",
            "Cestoda_major_residue": c["Major_residue"],
            "Cestoda_major_fraction": f"{c['Major_fraction']:.6f}",
            "Cestoda_residue_counts": c["Residue_counts"],
            "Trematoda_species": t["Species_total"], "Trematoda_callable": t["Callable"],
            "Trematoda_occupancy": f"{t['Occupancy']:.6f}",
            "Trematoda_major_residue": t["Major_residue"],
            "Trematoda_major_fraction": f"{t['Major_fraction']:.6f}",
            "Trematoda_residue_counts": t["Residue_counts"],
            "Lineage_fixed_status": status,
        })

        states = {species: seq[column] for species, seq in alignment.items()}
        possible, parsimony_score = sankoff_global_sets(tree, states)
        for group in FOCAL:
            node = focal_nodes[group]
            parent = node.parent
            child_set = possible[node]
            parent_set = possible[parent] if parent else set()
            unambiguous = bool(parent and len(child_set) == 1 and len(parent_set) == 1)
            forced_change = bool(parent and child_set.isdisjoint(parent_set))
            timing_rows.append({
                **shared, "Lineage": group, "Lineage_species": len(focal_species[group]),
                "MRCA_globally_optimal_states": set_text(child_set),
                "Parent_globally_optimal_states": set_text(parent_set) if parent else "NA",
                "Minimum_parsimony_score": parsimony_score,
                "Forced_stem_change_across_all_optimal_reconstructions": (
                    "YES" if forced_change else "NO"),
                "Timing_confidence": ("UNAMBIGUOUS" if unambiguous else
                                      "AMBIGUOUS_MINIMUM_CHANGE_RECONSTRUCTION"),
                "Interpretation_limit": "descriptive parsimony timing; not a coevolution test",
            })

        matched = domain_rows_for(candidate, mappings)
        if not matched:
            raise ValueError(f"No domain mapping rows for SF3B1 column {column + 1}")
        for row in matched:
            function_rows.append({
                **shared, "Reference_role": row["Reference_role"],
                "Reference_species": row.get("Reference_species", ""),
                "Protein_position_1based": row.get("Protein_position_1based", ""),
                "Mapping_status": row["Mapping_status"],
                "Analysis": row.get("Analysis", ""),
                "Feature_class": row.get("Feature_class", ""),
                "Signature_accession": row.get("Signature_accession", ""),
                "Signature_description": row.get("Signature_description", ""),
                "Region_start_1based": row.get("Region_start_1based", ""),
                "Region_end_1based": row.get("Region_end_1based", ""),
                "InterPro_accession": row.get("InterPro_accession", ""),
                "InterPro_description": row.get("InterPro_description", ""),
                "Functional_interface_status": "NOT_TESTED_REQUIRES_CURATED_STRUCTURE_MAPPING",
            })

    prefix = Path(args.out_prefix)
    write_tsv(str(prefix) + "_lineage_fixed_residues.tsv", fixed_rows,
              list(fixed_rows[0]))
    write_tsv(str(prefix) + "_ancestral_change_events.tsv", timing_rows,
              list(timing_rows[0]))
    write_tsv(str(prefix) + "_functional_region_mapping.tsv", function_rows,
              list(function_rows[0]))
    write_tsv(str(prefix) + "_analysis_parameters.tsv", [
        {"Parameter": "Candidates", "Value": str(Path(args.candidates).resolve())},
        {"Parameter": "Dataset_manifest", "Value": str(Path(args.dataset_manifest).resolve())},
        {"Parameter": "Species_metadata", "Value": str(Path(args.species_meta).resolve())},
        {"Parameter": "Domain_mapping", "Value": str(Path(args.domain_mapping).resolve())},
        {"Parameter": "Ancestral_method", "Value":
         "Sankoff equal-cost parsimony; globally optimal marginal state sets"},
        {"Parameter": "Functional_interface_mapping", "Value": "NOT_PERFORMED_WITHOUT_CURATED_COORDINATES"},
    ], ["Parameter", "Value"])
    unambiguous = sum(r["Timing_confidence"] == "UNAMBIGUOUS" and
                      r["Forced_stem_change_across_all_optimal_reconstructions"] == "YES"
                      for r in timing_rows)
    write_tsv(str(prefix) + "_run_qc.tsv", [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "SF3B1_candidates", "Value": len(candidates)},
        {"Metric": "Fixed_difference_candidates", "Value": sum(
            r["Lineage_fixed_status"] == "FIXED_DIFFERENCE" for r in fixed_rows)},
        {"Metric": "Ancestral_event_rows", "Value": len(timing_rows)},
        {"Metric": "Unambiguous_focal_stem_changes", "Value": unambiguous},
        {"Metric": "Functional_mapping_rows", "Value": len(function_rows)},
        {"Metric": "Tree_alignment_tip_match", "Value": "YES"},
        {"Metric": "Interpretation", "Value":
         "descriptive candidate timing; no residue-peak coevolution or causal claim"},
    ], ["Metric", "Value"])
    print(f"PASS: {len(candidates)} SF3B1 candidates; {unambiguous} unambiguous focal stem changes")


if __name__ == "__main__":
    main()
