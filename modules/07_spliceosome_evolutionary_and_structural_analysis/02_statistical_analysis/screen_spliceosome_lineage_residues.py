#!/usr/bin/env python3
"""Screen audited orthologues for lineage-associated alignment residues.

This is a descriptive candidate screen, not a phylogenetically independent
association test or a functional/domain annotation.
"""
import argparse
import csv
from collections import Counter
from pathlib import Path


AA = set("ACDEFGHIKLMNPQRSTVWY")
SCOPES = ("PRIMARY", "NO_FOCAL_LONG")
COMPONENTS = ("SF3B1", "U2AF2")


def table(path):
    with open(path, encoding="utf-8-sig", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def fasta(path):
    result, name, parts = {}, None, []
    with open(path, encoding="utf-8-sig") as h:
        for line in h:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in result:
                        raise ValueError(f"Duplicate FASTA ID {name}: {path}")
                    result[name] = "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line)
    if name is not None:
        if name in result:
            raise ValueError(f"Duplicate FASTA ID {name}: {path}")
        result[name] = "".join(parts).upper()
    return result


def write(path, rows, fields):
    if path.exists():
        raise FileExistsError(path)
    with open(path, "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def ref_species(aln, species):
    lengths = sorted((sum(c in AA for c in aln[s]), s) for s in species)
    if not lengths:
        raise ValueError("Empty reference group")
    return lengths[len(lengths)//2][1]


def residue_map(seq):
    n, out = 0, []
    for c in seq:
        if c not in "-.":
            n += 1
            out.append(str(n))
        else:
            out.append("NA")
    return out


def scan(dataset, groups, min_c, min_t, occupancy, majority, minority, anchor):
    component, scope = dataset["Component"], dataset["Scope"]
    protein, aln = fasta(dataset["Protein_FASTA"]), fasta(dataset["Alignment_FASTA"])
    if not protein or set(protein) != set(aln):
        raise ValueError(f"Protein/alignment species mismatch: {component} {scope}")
    ncol = {len(seq) for seq in aln.values()}
    if len(ncol) != 1:
        raise ValueError(f"Unequal alignment lengths: {component} {scope}")
    for species, seq in aln.items():
        ungap = "".join(c for c in seq if c not in "-.")
        if ungap != protein[species]:
            raise ValueError(f"Alignment/raw protein mismatch: {component} {scope} {species}")
    unknown = set(aln) - set(groups)
    if unknown:
        raise ValueError(f"Unknown species: {sorted(unknown)}")
    c_species = sorted(s for s in aln if groups[s] == "Cestoda")
    t_species = sorted(s for s in aln if groups[s] == "Trematoda")
    if len(c_species) < min_c or len(t_species) < min_t:
        raise ValueError(f"Insufficient focal coverage: {component} {scope}")
    c_ref, t_ref = ref_species(aln, c_species), ref_species(aln, t_species)
    c_map, t_map = residue_map(aln[c_ref]), residue_map(aln[t_ref])
    if anchor not in aln:
        raise ValueError(f"Missing common anchor {anchor}: {component} {scope}")
    anchor_map = residue_map(aln[anchor])
    rows = []
    for j in range(next(iter(ncol))):
        c = Counter(aln[s][j] for s in c_species if aln[s][j] in AA)
        t = Counter(aln[s][j] for s in t_species if aln[s][j] in AA)
        nc, nt = sum(c.values()), sum(t.values())
        if nc < min_c or nt < min_t:
            continue
        if nc / len(c_species) < occupancy or nt / len(t_species) < occupancy:
            continue
        c_top, c_count = c.most_common(1)[0]
        t_top, t_count = t.most_common(1)[0]
        if c_top == t_top:
            continue
        c_freq, t_freq = c_count/nc, t_count/nt
        c_in_t, t_in_c = t[c_top]/nt, c[t_top]/nc
        tvd = 0.5 * sum(abs(c[a]/nc - t[a]/nt) for a in AA)
        flag = (c_freq >= majority and t_freq >= majority and
                c_in_t <= minority and t_in_c <= minority)
        rows.append({
            "Component": component, "Orthogroup": dataset["Orthogroup"],
            "Scope": scope, "Alignment_column_1based": j+1,
            "Cestoda_species": len(c_species), "Trematoda_species": len(t_species),
            "Cestoda_callable": nc, "Trematoda_callable": nt,
            "Cestoda_major_residue": c_top, "Cestoda_major_fraction": f"{c_freq:.6f}",
            "Trematoda_major_residue": t_top, "Trematoda_major_fraction": f"{t_freq:.6f}",
            "Cestoda_residue_in_Trematoda": f"{c_in_t:.6f}",
            "Trematoda_residue_in_Cestoda": f"{t_in_c:.6f}",
            "Total_variation_distance": f"{tvd:.6f}",
            "Screen_candidate": "YES" if flag else "NO",
            "Cestoda_reference_species": c_ref, "Cestoda_reference_position_1based": c_map[j],
            "Trematoda_reference_species": t_ref, "Trematoda_reference_position_1based": t_map[j],
            "Anchor_species": anchor, "Anchor_position_1based": anchor_map[j],
            "Region_annotation": "UNMAPPED_NO_DOMAIN_COORDINATES",
        })
    return rows, len(aln), next(iter(ncol)), c_ref, t_ref


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dataset-manifest", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--minimum-cestoda", type=int, default=10)
    p.add_argument("--minimum-trematoda", type=int, default=8)
    p.add_argument("--minimum-occupancy", type=float, default=0.8)
    p.add_argument("--majority-fraction", type=float, default=0.7)
    p.add_argument("--opposite-fraction-maximum", type=float, default=0.2)
    a = p.parse_args()
    if not (0 < a.minimum_occupancy <= 1 and 0 < a.majority_fraction <= 1 and
            0 <= a.opposite_fraction_maximum < a.majority_fraction):
        p.error("Invalid screening thresholds")
    meta = table(a.species_meta)
    if not meta or not {"Species", "Group"}.issubset(meta[0]):
        raise ValueError("Species metadata missing Species/Group")
    groups = {r["Species"]: r["Group"] for r in meta}
    if len(groups) != len(meta):
        raise ValueError("Duplicate species in metadata")
    datasets = table(a.dataset_manifest)
    chosen = {(r["Component"], r["Scope"]): r for r in datasets
              if r["Component"] in COMPONENTS and r["Scope"] in SCOPES}
    if len(chosen) != 4 or any(r["Status"] != "PASS" for r in chosen.values()):
        raise ValueError("Expected four PASS component/scope datasets")
    prefix = Path(a.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    positions, summaries = [], []
    for component in COMPONENTS:
        p_species = set(fasta(chosen[(component, "PRIMARY")]["Alignment_FASTA"]))
        l_species = set(fasta(chosen[(component, "NO_FOCAL_LONG")]["Alignment_FASTA"]))
        common = sorted(p_species & l_species)
        if not common:
            raise ValueError(f"No shared anchor species for {component}")
        anchor = "Drer" if "Drer" in common else common[0]
        for scope in SCOPES:
            print(f"[scan] {component} {scope}", flush=True)
            out, nseq, ncol, cref, tref = scan(
                chosen[(component, scope)], groups, a.minimum_cestoda,
                a.minimum_trematoda, a.minimum_occupancy,
                a.majority_fraction, a.opposite_fraction_maximum,
                anchor,
            )
            positions += out
            summaries.append({"Component": component, "Scope": scope,
                              "Sequences": nseq, "Alignment_columns": ncol,
                              "Divergent_callable_columns": len(out),
                              "Screen_candidates": sum(r["Screen_candidate"] == "YES" for r in out),
                              "Cestoda_reference_species": cref,
                              "Trematoda_reference_species": tref})
    by_key = {(r["Component"], r["Scope"], r["Anchor_position_1based"]): r
              for r in positions if r["Screen_candidate"] == "YES" and
              r["Anchor_position_1based"] != "NA"}
    concordant = []
    for component in COMPONENTS:
        pri = {k[2]: r for k, r in by_key.items()
               if k[0] == component and k[1] == "PRIMARY"}
        no_long = {k[2]: r for k, r in by_key.items()
                   if k[0] == component and k[1] == "NO_FOCAL_LONG"}
        for anchor_pos, r in pri.items():
            other = no_long.get(anchor_pos)
            if other and (r["Cestoda_major_residue"], r["Trematoda_major_residue"]) == (
                    other["Cestoda_major_residue"], other["Trematoda_major_residue"]):
                concordant.append({**r, "NO_FOCAL_LONG_TVD": other["Total_variation_distance"]})
    positions_fields = list(positions[0]) if positions else [
        "Component", "Orthogroup", "Scope", "Alignment_column_1based",
        "Cestoda_species", "Trematoda_species", "Cestoda_callable", "Trematoda_callable",
        "Cestoda_major_residue", "Cestoda_major_fraction", "Trematoda_major_residue",
        "Trematoda_major_fraction", "Cestoda_residue_in_Trematoda",
        "Trematoda_residue_in_Cestoda", "Total_variation_distance", "Screen_candidate",
        "Cestoda_reference_species", "Cestoda_reference_position_1based",
        "Trematoda_reference_species", "Trematoda_reference_position_1based",
        "Anchor_species", "Anchor_position_1based",
        "Region_annotation"]
    write(Path(str(prefix)+"_position_screen.tsv"), positions, positions_fields)
    write(Path(str(prefix)+"_scope_concordant_candidates.tsv"), concordant,
          positions_fields + ["NO_FOCAL_LONG_TVD"])
    write(Path(str(prefix)+"_component_summary.tsv"), summaries, list(summaries[0]))
    parameters = [
        {"Parameter": "Dataset_manifest", "Value": str(Path(a.dataset_manifest).resolve())},
        {"Parameter": "Species_metadata", "Value": str(Path(a.species_meta).resolve())},
        {"Parameter": "Components", "Value": ",".join(COMPONENTS)},
        {"Parameter": "Scopes", "Value": ",".join(SCOPES)},
        {"Parameter": "Minimum_cestoda", "Value": a.minimum_cestoda},
        {"Parameter": "Minimum_trematoda", "Value": a.minimum_trematoda},
        {"Parameter": "Minimum_occupancy", "Value": a.minimum_occupancy},
        {"Parameter": "Majority_fraction", "Value": a.majority_fraction},
        {"Parameter": "Opposite_fraction_maximum", "Value": a.opposite_fraction_maximum},
        {"Parameter": "Cross_scope_matching", "Value": "common anchor species ungapped residue coordinate"},
        {"Parameter": "Region_annotation", "Value": "not inferred without verified domain coordinates"},
    ]
    write(Path(str(prefix)+"_analysis_parameters.tsv"), parameters, ["Parameter", "Value"])
    qc = [{"Metric": "Run_status", "Value": "PASS"},
          {"Metric": "Datasets", "Value": 4},
          {"Metric": "Position_rows", "Value": len(positions)},
          {"Metric": "Concordant_candidates", "Value": len(concordant)},
          {"Metric": "Domain_coordinate_status", "Value": "NOT_AVAILABLE_NOT_INFERRED"},
          {"Metric": "Interpretation", "Value": "descriptive candidate screen; no evolutionary independence or causal claim"}]
    write(Path(str(prefix)+"_run_qc.tsv"), qc, ["Metric", "Value"])
    print(f"PASS: {len(concordant)} concordant candidate alignment columns", flush=True)


if __name__ == "__main__":
    main()
