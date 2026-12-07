#!/usr/bin/env python3
"""Audit three-dimensional contacts of prioritized human-mapped SF3B1 sites.

The analysis uses legacy PDB coordinates and UniProt DBREF records. Distances
are minimum heavy-atom distances and are descriptive, not energetic effects.
"""

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path


AA3 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q",
    "GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K",
    "MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
    "TYR":"Y","VAL":"V","MSE":"M",
}
RNA_NAMES = {"A", "C", "G", "U", "I", "DA", "DC", "DG", "DT", "DU"}
ACCESSIONS = {"SF3B1":"O75533", "SF3B3":"Q15393", "PHF5A":"Q7RTV0"}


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
        writer.writeheader(); writer.writerows(rows)


def parse_pdb(path):
    path = Path(path)
    pdb_id = path.stem.split(".")[0].upper()
    dbref = defaultdict(set)
    seqres_counts = {}
    atoms = []
    resolution = "NA"
    with path.open(encoding="ascii", errors="replace") as handle:
        for line in handle:
            if line.startswith("REMARK   2 RESOLUTION."):
                match = re.search(r"([0-9]+(?:\.[0-9]+)?) ANGSTROMS", line)
                if match:
                    resolution = match.group(1)
            if line.startswith("DBREF "):
                parts = line.split()
                if len(parts) >= 7:
                    dbref[parts[2]].add(parts[6])
            if line.startswith("SEQRES"):
                parts = line.split()
                if len(parts) >= 4:
                    try:
                        seqres_counts[parts[2]] = int(parts[3])
                    except ValueError:
                        pass
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            alt = line[16:17]
            if alt not in (" ", "A", "1"):
                continue
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            atom_name = line[12:16].strip()
            if element == "H" or (not element and atom_name.startswith("H")):
                continue
            try:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                resseq = int(line[22:26])
            except ValueError:
                continue
            atoms.append({
                "record": line[:6].strip(), "atom": atom_name,
                "resname": line[17:20].strip().upper(), "chain": line[21:22],
                "resseq": resseq, "icode": line[26:27].strip(),
                "x": x, "y": y, "z": z,
            })
    if not atoms:
        raise ValueError(f"No atoms parsed from {path}")
    return pdb_id, resolution, dbref, seqres_counts, atoms


def distance(a, b):
    return math.sqrt((a["x"]-b["x"])**2 + (a["y"]-b["y"])**2 +
                     (a["z"]-b["z"])**2)


def minimum_pair(left, right):
    if not left or not right:
        return None, None, None
    best = (float("inf"), None, None)
    for a in left:
        for b in right:
            d = distance(a, b)
            if d < best[0]:
                best = (d, a, b)
    return best


def fmt(value):
    return "NA" if value is None else f"{value:.3f}"


def residue_label(atom):
    if atom is None:
        return "NA"
    return f"{atom['chain']}:{atom['resname']}{atom['resseq']}{atom['icode']}:{atom['atom']}"


def contact_class(value):
    if value is None:
        return "NOT_AVAILABLE"
    if value <= 4.5:
        return "DIRECT_CONTACT"
    if value <= 8.0:
        return "NEAR_CONTACT"
    if value <= 12.0:
        return "LOCAL_STRUCTURAL_NEIGHBOR"
    return "DISTANT"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--pdb", nargs="+", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--contact-cutoff", type=float, default=5.0)
    args = parser.parse_args()

    rows = read_tsv(args.candidates)
    required = {"Evidence_priority", "Parsimony_stem_lineage", "Human_position_1based",
                "Human_residue", "Anchor_position_1based", "ML_parent_state",
                "ML_lineage_MRCA_state"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError("Candidate table is empty or missing required columns")
    candidates = [r for r in rows if r["Evidence_priority"] == "TIER1_ML_AND_CURATED_PROXIMITY"]
    if not candidates:
        raise ValueError("No TIER1 candidates")
    if len({r["Human_position_1based"] for r in candidates}) != len(candidates):
        raise ValueError("Duplicate TIER1 human positions")

    detail, qc_rows, contact_rows = [], [], []
    for pdb_path in args.pdb:
        pdb_id, resolution, dbref, seqres_counts, atoms = parse_pdb(pdb_path)
        chains_by_component = {
            component: sorted(chain for chain, accessions in dbref.items() if accession in accessions)
            for component, accession in ACCESSIONS.items()
        }
        sf3b1_chains = chains_by_component["SF3B1"]
        if not sf3b1_chains:
            raise ValueError(f"{pdb_id}: no O75533 DBREF chain")
        component_atoms = {
            component: [a for a in atoms if a["chain"] in chains]
            for component, chains in chains_by_component.items()
        }
        rna_by_chain = defaultdict(list)
        for atom in atoms:
            if atom["resname"] in RNA_NAMES:
                rna_by_chain[atom["chain"]].append(atom)
        rna_chain_counts = {}
        for chain, chain_atoms in rna_by_chain.items():
            residues = {(a["resseq"], a["icode"], a["resname"]) for a in chain_atoms}
            rna_chain_counts[chain] = len(residues)
        declared_rna_counts = {c: seqres_counts.get(c, n)
                               for c, n in rna_chain_counts.items()}
        short_rna = {c for c, n in declared_rna_counts.items() if n <= 30}
        long_rna = set(rna_chain_counts) - short_rna
        groups = {
            "RNA_ALL": [a for values in rna_by_chain.values() for a in values],
            "BPS_SHORT_RNA": [a for c in short_rna for a in rna_by_chain[c]],
            "U2_LONG_RNA": [a for c in long_rna for a in rna_by_chain[c]],
            "PHF5A": component_atoms["PHF5A"],
            "SF3B3": component_atoms["SF3B3"],
            "POCKET_R1074": [a for a in component_atoms["SF3B1"] if a["resseq"] == 1074],
            "MODULATOR_9B0": [a for a in atoms if a["resname"] == "9B0"],
        }
        qc_rows.append({
            "PDB_ID": pdb_id, "Resolution_A": resolution,
            "SF3B1_chains": ";".join(sf3b1_chains),
            "SF3B3_chains": ";".join(chains_by_component["SF3B3"]) or "NONE",
            "PHF5A_chains": ";".join(chains_by_component["PHF5A"]) or "NONE",
            "RNA_chains_residue_counts": ";".join(f"{c}:{rna_chain_counts[c]}" for c in sorted(rna_chain_counts)) or "NONE",
            "RNA_chains_declared_lengths": ";".join(f"{c}:{declared_rna_counts[c]}" for c in sorted(declared_rna_counts)) or "NONE",
            "BPS_short_RNA_chains": ";".join(sorted(short_rna)) or "NONE",
            "U2_long_RNA_chains": ";".join(sorted(long_rna)) or "NONE",
            "Modulator_9B0_atoms": len(groups["MODULATOR_9B0"]),
        })
        for candidate in candidates:
            position = int(candidate["Human_position_1based"])
            target = [a for a in component_atoms["SF3B1"] if a["resseq"] == position]
            observed = sorted({AA3.get(a["resname"], a["resname"]) for a in target})
            observed_text = "/".join(observed) if observed else "NOT_MODELLED"
            residue_match = "YES" if observed == [candidate["Human_residue"]] else (
                "NOT_MODELLED" if not target else "NO")
            out = {
                "PDB_ID": pdb_id, "Resolution_A": resolution,
                "Lineage": candidate["Parsimony_stem_lineage"],
                "Human_position_1based": position,
                "Expected_human_residue": candidate["Human_residue"],
                "Observed_structure_residue": observed_text,
                "Residue_identity_match": residue_match,
                "Ancestral_change": f"{candidate['ML_parent_state']}->{candidate['ML_lineage_MRCA_state']}",
                "SF3B1_chain": ";".join(sf3b1_chains),
                "Target_atoms": len(target),
            }
            nearest_all = []
            for group_name, other_atoms in groups.items():
                d, _, partner = minimum_pair(target, other_atoms)
                out[f"Distance_to_{group_name}_A"] = fmt(d)
                out[f"{group_name}_contact_class"] = contact_class(d)
                out[f"Nearest_{group_name}_atom"] = residue_label(partner)
                if d is not None:
                    nearest_all.append((d, group_name, partner))
            if nearest_all:
                d, group_name, partner = min(nearest_all, key=lambda x: x[0])
                out["Nearest_functional_group"] = group_name
                out["Nearest_functional_distance_A"] = fmt(d)
                out["Nearest_functional_atom"] = residue_label(partner)
            else:
                out["Nearest_functional_group"] = "NONE"
                out["Nearest_functional_distance_A"] = "NA"
                out["Nearest_functional_atom"] = "NA"
            detail.append(out)

            excluded = set(sf3b1_chains)
            for atom in atoms:
                if atom["chain"] in excluded and atom["resname"] in AA3:
                    continue
                if atom["resname"] in {"HOH", "WAT"}:
                    continue
                d, _, _ = minimum_pair(target, [atom])
                if d is not None and d <= args.contact_cutoff:
                    contact_rows.append({
                        "PDB_ID": pdb_id, "Lineage": candidate["Parsimony_stem_lineage"],
                        "Human_position_1based": position,
                        "Contact_distance_A": fmt(d), "Partner_chain": atom["chain"],
                        "Partner_resname": atom["resname"], "Partner_resseq": atom["resseq"],
                        "Partner_icode": atom["icode"] or ".", "Partner_atom": atom["atom"],
                    })

    summary = []
    for candidate in candidates:
        position = candidate["Human_position_1based"]
        selected = [r for r in detail if str(r["Human_position_1based"]) == position]
        out = {
            "Lineage": candidate["Parsimony_stem_lineage"],
            "Human_position_1based": position, "Human_residue": candidate["Human_residue"],
            "Ancestral_change": f"{candidate['ML_parent_state']}->{candidate['ML_lineage_MRCA_state']}",
            "Structures_modelled_n": sum(r["Target_atoms"] > 0 for r in selected),
        }
        for group_name in ("RNA_ALL", "BPS_SHORT_RNA", "U2_LONG_RNA", "PHF5A", "SF3B3", "POCKET_R1074", "MODULATOR_9B0"):
            key = f"Distance_to_{group_name}_A"
            available = [(float(r[key]), r["PDB_ID"]) for r in selected if r[key] != "NA"]
            if available:
                value, pdb_id = min(available)
                out[f"Minimum_{group_name}_distance_A"] = f"{value:.3f}"
                out[f"Minimum_{group_name}_structure"] = pdb_id
                out[f"{group_name}_overall_class"] = contact_class(value)
            else:
                out[f"Minimum_{group_name}_distance_A"] = "NA"
                out[f"Minimum_{group_name}_structure"] = "NA"
                out[f"{group_name}_overall_class"] = "NOT_AVAILABLE"
        direct = [g for g in ("RNA_ALL", "BPS_SHORT_RNA", "U2_LONG_RNA", "PHF5A", "SF3B3", "POCKET_R1074", "MODULATOR_9B0")
                  if out[f"{g}_overall_class"] == "DIRECT_CONTACT"]
        near = [g for g in ("RNA_ALL", "BPS_SHORT_RNA", "U2_LONG_RNA", "PHF5A", "SF3B3", "POCKET_R1074", "MODULATOR_9B0")
                if out[f"{g}_overall_class"] == "NEAR_CONTACT"]
        out["Direct_contact_groups"] = ";".join(direct) or "NONE"
        out["Near_contact_groups"] = ";".join(near) or "NONE"
        out["Structural_priority"] = ("DIRECT_FUNCTIONAL_CONTACT" if direct else
                                      "NEAR_FUNCTIONAL_CONTACT" if near else
                                      "NO_CLOSE_FUNCTIONAL_CONTACT")
        out["Interpretation_limit"] = "minimum heavy-atom distances in human experimental structures; no energetic or mutational effect inferred"
        summary.append(out)

    prefix = Path(args.out_prefix)
    write_tsv(str(prefix) + "_structure_qc.tsv", qc_rows, list(qc_rows[0]))
    write_tsv(str(prefix) + "_candidate_structure_distances.tsv", detail, list(detail[0]))
    contact_fields = ["PDB_ID","Lineage","Human_position_1based","Contact_distance_A",
                      "Partner_chain","Partner_resname","Partner_resseq","Partner_icode","Partner_atom"]
    write_tsv(str(prefix) + "_atomic_contacts_le5A.tsv", contact_rows, contact_fields)
    write_tsv(str(prefix) + "_candidate_summary.tsv", summary, list(summary[0]))
    failures = []
    if any(r["Structures_modelled_n"] == 0 for r in summary):
        failures.append("candidate_not_modelled_in_any_structure")
    if any(r["Residue_identity_match"] == "NO" for r in detail):
        failures.append("human_residue_identity_mismatch")
    write_tsv(str(prefix) + "_analysis_parameters.tsv", [
        {"Parameter":"Candidate_table","Value":str(Path(args.candidates).resolve())},
        {"Parameter":"PDB_structures","Value":";".join(str(Path(p).resolve()) for p in args.pdb)},
        {"Parameter":"Distance_definition","Value":"minimum non-hydrogen atom distance"},
        {"Parameter":"Direct_contact_threshold_A","Value":"4.5"},
        {"Parameter":"Near_contact_threshold_A","Value":"8.0"},
        {"Parameter":"Atomic_contact_output_cutoff_A","Value":args.contact_cutoff},
    ], ["Parameter","Value"])
    write_tsv(str(prefix) + "_run_qc.tsv", [
        {"Metric":"Run_status","Value":"PASS" if not failures else "REVIEW_REQUIRED"},
        {"Metric":"Tier1_candidates","Value":len(candidates)},
        {"Metric":"Structures","Value":len(args.pdb)},
        {"Metric":"Candidate_structure_rows","Value":len(detail)},
        {"Metric":"Candidates_modelled_at_least_once","Value":sum(r["Structures_modelled_n"] > 0 for r in summary)},
        {"Metric":"Candidates_with_direct_functional_contact","Value":sum(r["Structural_priority"] == "DIRECT_FUNCTIONAL_CONTACT" for r in summary)},
        {"Metric":"Candidates_with_near_functional_contact","Value":sum(r["Structural_priority"] == "NEAR_FUNCTIONAL_CONTACT" for r in summary)},
        {"Metric":"QC_failures","Value":";".join(failures) or "NONE"},
        {"Metric":"Interpretation","Value":"descriptive experimental-structure proximity; not a causal or energetic test"},
    ], ["Metric","Value"])
    print(f"Completed {len(candidates)} candidates across {len(args.pdb)} structures; QC={'PASS' if not failures else 'REVIEW_REQUIRED'}")


if __name__ == "__main__":
    main()
