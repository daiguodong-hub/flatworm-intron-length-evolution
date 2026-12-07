#!/usr/bin/env python3
"""Prepare auditable OrthoGroup protein FASTAs for strict spliceosome candidates.

This is a follow-up to the strict KO-supported candidate-to-Orthogroup map.
Orthogroup membership and tree placement are context for candidate identity;
they do not alone establish gene loss, copy number, or causal coevolution.
"""

import argparse
import csv
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path


SPECIES_ALIASES = {"EcanG6": "EcG6", "EgraG1": "EgG1", "EgraG3": "EgG3",
                   "Tpis": "Tpi", "Drer_protein1": "Drer"}
VALID_AA = set("ABCDEFGHIKLMNPQRSTVWXYZJUO")


def read_tsv(path):
    with Path(path).expanduser().open(encoding="utf-8-sig", errors="replace", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write_tsv(path, rows, fields):
    p = Path(path).expanduser()
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: ("NA" if row.get(k) in (None, "") else row[k]) for k in fields})


def id_variants(raw):
    raw = raw.strip().split()[0]
    out = [raw]
    for pat in (r"^.+?_protein\d?_(.+)$", r"^protein:(.+)$"):
        m = re.match(pat, raw)
        if m:
            out.append(m.group(1))
    if raw.startswith("transcript_"):
        out.append("transcript:" + raw[len("transcript_"):])
    if raw.startswith("transcript:"):
        out.append("transcript_" + raw[len("transcript:"):])
    return list(dict.fromkeys(out))


def normalize_species(raw, known):
    x = raw.strip()
    if x in known:
        return x
    x = SPECIES_ALIASES.get(x, x)
    x = re.sub(r"_protein\d*$", "", x)
    x = SPECIES_ALIASES.get(x, x)
    return x if x in known else None


def read_fasta(path):
    records, header, seq = [], None, []
    with Path(path).open(encoding="utf-8", errors="replace") as h:
        for line in h:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header, seq = line[1:].strip(), []
            elif header is None:
                raise RuntimeError(f"Sequence before FASTA header in {path}")
            else:
                seq.append("".join(line.split()))
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--candidate-mapping", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--orthogroups", required=True)
    p.add_argument("--orthogroup-sequences", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--output-prefix", required=True)
    p.add_argument("--min-sequences", type=int, default=20)
    p.add_argument("--min-length-fraction", type=float, default=0.35)
    return p.parse_args()


def main():
    a = parse_args()
    outdir = Path(a.output_dir).expanduser()
    fasta_dir = outdir / "candidate_fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    meta = read_tsv(a.species_meta)
    if not meta or not {"Species", "Group"} <= set(meta[0]):
        raise RuntimeError("Species metadata needs Species and Group columns")
    species_order = [r["Species"].strip() for r in meta]
    species_set = set(species_order)
    species_group = {r["Species"].strip(): r["Group"].strip() for r in meta}
    if len(species_set) != 50 or sum(species_group[s] == "Cestoda" for s in species_order) != 19 or sum(species_group[s] == "Trematoda" for s in species_order) != 11:
        raise RuntimeError("Expected the validated 50-species cohort (19 Cestoda, 11 Trematoda)")

    candidates = read_tsv(a.candidate_mapping)
    required = {"Species", "Group", "KO", "Protein_ID", "Orthogroup", "Mapping_status"}
    if not candidates or not required <= set(candidates[0]):
        raise RuntimeError(f"Candidate mapping requires columns: {sorted(required)}")
    candidates = [r for r in candidates if r["Mapping_status"] == "UNIQUE_ORTHOGROUP_MEMBERSHIP"]
    if not candidates:
        raise RuntimeError("No uniquely mapped strict candidates")
    pairs = defaultdict(list)
    ogs = set()
    conflicts = []
    for r in candidates:
        if r["Species"] not in species_set or r["Group"] != species_group.get(r["Species"]):
            conflicts.append({"Item": r.get("Protein_ID", "NA"), "Reason": "CANDIDATE_SPECIES_GROUP_CONFLICT", "Detail": r.get("Species", "NA")})
            continue
        if ";" in r["Orthogroup"]:
            conflicts.append({"Item": r["Protein_ID"], "Reason": "NON_UNIQUE_OG_IN_MAPPING", "Detail": r["Orthogroup"]})
            continue
        pairs[(r["KO"], r["Orthogroup"])].append(r)
        ogs.add(r["Orthogroup"])
    if conflicts:
        raise RuntimeError(f"Candidate mapping conflicts: {len(conflicts)}; see output conflicts file")

    print(f"[1/5] Loading membership for {len(ogs)} candidate Orthogroups", file=sys.stderr, flush=True)
    membership = {}
    protein_index = defaultdict(set)
    with Path(a.orthogroups).expanduser().open(encoding="utf-8-sig", errors="replace", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        if not reader.fieldnames or reader.fieldnames[0] != "Orthogroup":
            raise RuntimeError("Orthogroups.tsv must start with Orthogroup")
        colmap = {}
        for col in reader.fieldnames[1:]:
            sp = normalize_species(col, species_set)
            if sp is None:
                raise RuntimeError(f"Unresolved species column in Orthogroups.tsv: {col}")
            if sp in colmap.values():
                raise RuntimeError(f"Duplicate species columns resolve to {sp}")
            colmap[col] = sp
        if set(colmap.values()) != species_set:
            raise RuntimeError("Orthogroups.tsv does not match the validated 50-species cohort")
        for row in reader:
            og = row["Orthogroup"].strip()
            if og not in ogs:
                continue
            by_species = defaultdict(list)
            for col, sp in colmap.items():
                for protein in (x.strip() for x in (row.get(col) or "").split(",") if x.strip()):
                    by_species[sp].append(protein)
                    for v in id_variants(protein):
                        protein_index[v].add((og, sp, protein))
            membership[og] = by_species
    if set(membership) != ogs:
        raise RuntimeError(f"Missing Orthogroup membership rows: {sorted(ogs-set(membership))[:10]}")

    print("[2/5] Reading OrthoFinder Orthogroup_Sequences", file=sys.stderr, flush=True)
    seqroot = Path(a.orthogroup_sequences).expanduser()
    seq_by_member = {}
    fasta_audit = []
    for og in sorted(ogs):
        found = [p for ext in ("fa", "faa", "fasta") for p in [seqroot / f"{og}.{ext}"] if p.is_file() and p.stat().st_size]
        if len(found) != 1:
            fasta_audit.append({"Orthogroup": og, "Fasta_file": ";".join(map(str, found)) or "NA", "Expected_members": sum(map(len, membership[og].values())), "Fasta_records": 0, "Mapped_records": 0, "Status": "FASTA_MISSING_OR_NONUNIQUE"})
            continue
        recs = read_fasta(found[0])
        mapped, seen = 0, set()
        for header, seq in recs:
            matches = set()
            for v in id_variants(header):
                matches.update(x for x in protein_index.get(v, set()) if x[0] == og)
            if len(matches) != 1:
                conflicts.append({"Item": header, "Reason": "FASTA_HEADER_MAPPING_FAILED_OR_AMBIGUOUS", "Detail": f"{og};matches={len(matches)}"})
                continue
            key = next(iter(matches))
            if key in seen:
                conflicts.append({"Item": header, "Reason": "DUPLICATE_FASTA_MEMBER", "Detail": og})
                continue
            seen.add(key)
            seq_by_member[key] = seq.upper().rstrip("*")
            mapped += 1
        expected = sum(map(len, membership[og].values()))
        status = "PASS" if mapped == expected and len(recs) == expected else "MEMBER_COUNT_MISMATCH"
        fasta_audit.append({"Orthogroup": og, "Fasta_file": str(found[0]), "Expected_members": expected, "Fasta_records": len(recs), "Mapped_records": mapped, "Status": status})

    print("[3/5] QC and writing one sequence set per unique Orthogroup", file=sys.stderr, flush=True)
    qc_rows, manifest, candidate_summary, tip_map = [], [], [], []
    candidate_kos_by_member = defaultdict(set)
    for (ko, pair_og), rows in pairs.items():
        for row in rows:
            candidate_kos_by_member[(pair_og, row["Species"], row["Protein_ID"])].add(ko)
    for og in sorted(ogs):
        members = membership[og]
        all_records = []
        for sp in species_order:
            for protein in members.get(sp, []):
                seq0 = seq_by_member.get((og, sp, protein))
                if seq0 is None:
                    continue
                invalid = "".join(sorted(set(seq0) - VALID_AA))
                internal_stop = "*" in seq0
                all_records.append({"Species": sp, "Group": species_group[sp], "Protein_ID": protein,
                                    "Sequence": seq0, "Length_aa": len(seq0), "Invalid_characters": invalid or "NONE",
                                    "Internal_stop": "YES" if internal_stop else "NO"})
        usable_lengths = [x["Length_aa"] for x in all_records if x["Invalid_characters"] == "NONE" and x["Internal_stop"] == "NO"]
        med = statistics.median(usable_lengths) if usable_lengths else 0
        included = []
        per_species_index = defaultdict(int)
        for x in all_records:
            ratio = x["Length_aa"] / med if med else 0
            if x["Internal_stop"] == "YES":
                status = "EXCLUDE_INTERNAL_STOP"
            elif x["Invalid_characters"] != "NONE":
                status = "EXCLUDE_INVALID_AA"
            elif ratio < a.min_length_fraction:
                status = "EXCLUDE_SEVERE_FRAGMENT"
            else:
                status = "INCLUDE_TREE_INPUT"
                per_species_index[x["Species"]] += 1
                label = f"{og}__{x['Species']}__copy{per_species_index[x['Species']]:02d}"
                included.append((label, x["Sequence"]))
                tip_map.append({"Tree_label": label, "Orthogroup": og, "Species": x["Species"], "Group": x["Group"],
                                "Protein_ID": x["Protein_ID"],
                                "Strict_candidate_KOs": ";".join(sorted(candidate_kos_by_member.get((og, x["Species"], x["Protein_ID"]), set()))) or "NONE"})
            qc_rows.append({"Orthogroup": og, "Species": x["Species"], "Group": x["Group"], "Protein_ID": x["Protein_ID"],
                            "Length_aa": x["Length_aa"], "OG_median_length_aa": med, "Length_ratio": ratio,
                            "Internal_stop": x["Internal_stop"], "Invalid_characters": x["Invalid_characters"],
                            "Sequence_QC_status": status})
        fasta_path = fasta_dir / f"{og}.faa"
        with fasta_path.open("w", encoding="ascii", newline="\n") as h:
            for label, seq in included:
                h.write(f">{label}\n")
                for i in range(0, len(seq), 60):
                    h.write(seq[i:i+60] + "\n")
        groups_present = {species_group[x["Species"]] for x in all_records if x["Invalid_characters"] == "NONE" and x["Internal_stop"] == "NO" and x["Length_aa"] >= a.min_length_fraction * med}
        manifest.append({"Orthogroup": og, "Input_fasta": str(fasta_path), "Input_sequences": len(included),
                         "Species_included": len({x[0].split("__")[1] for x in included}),
                         "Cestoda_sequences": sum(x[0].split("__")[1] in species_set and species_group[x[0].split("__")[1]] == "Cestoda" for x in included),
                         "Trematoda_sequences": sum(x[0].split("__")[1] in species_set and species_group[x[0].split("__")[1]] == "Trematoda" for x in included),
                         "Focal_groups_present": ";".join(sorted(groups_present & {"Cestoda", "Trematoda"})),
                         "Ready_for_tree": "YES" if len(included) >= a.min_sequences and bool(groups_present & {"Cestoda", "Trematoda"}) else "NO"})
        for (ko, pair_og), rows in pairs.items():
            if pair_og != og:
                continue
            c_species = sorted({r["Species"] for r in rows if r["Group"] == "Cestoda"})
            t_species = sorted({r["Species"] for r in rows if r["Group"] == "Trematoda"})
            resolved = {(x["Species"], x["Protein_ID"]): x["Sequence_QC_status"] for x in qc_rows if x["Orthogroup"] == og}
            candidate_summary.append({"KO": ko, "Orthogroup": og,
                                      "Cestoda_candidate_species": len(c_species), "Trematoda_candidate_species": len(t_species),
                                      "Cestoda_candidate_species_list": ";".join(c_species) or "NONE",
                                      "Trematoda_candidate_species_list": ";".join(t_species) or "NONE",
                                      "Candidate_rows": len(rows),
                                      "Candidate_proteins_tree_eligible": sum(resolved.get((r["Species"], r["Protein_ID"])) == "INCLUDE_TREE_INPUT" for r in rows),
                                      "Candidate_proteins_excluded": sum(resolved.get((r["Species"], r["Protein_ID"])) != "INCLUDE_TREE_INPUT" for r in rows),
                                      "Interpretation": "strict_candidate_support_not_orthology_or_gene_loss_proof"})

    print("[4/5] Writing manifests and QC", file=sys.stderr, flush=True)
    prefix = a.output_prefix
    write_tsv(prefix + "_candidate_pair_summary.tsv", candidate_summary,
              ["KO", "Orthogroup", "Cestoda_candidate_species", "Trematoda_candidate_species", "Cestoda_candidate_species_list", "Trematoda_candidate_species_list", "Candidate_rows", "Candidate_proteins_tree_eligible", "Candidate_proteins_excluded", "Interpretation"])
    write_tsv(prefix + "_gene_tree_manifest.tsv", manifest,
              ["Orthogroup", "Input_fasta", "Input_sequences", "Species_included", "Cestoda_sequences", "Trematoda_sequences", "Focal_groups_present", "Ready_for_tree"])
    write_tsv(prefix + "_sequence_qc.tsv", qc_rows,
              ["Orthogroup", "Species", "Group", "Protein_ID", "Length_aa", "OG_median_length_aa", "Length_ratio", "Internal_stop", "Invalid_characters", "Sequence_QC_status"])
    write_tsv(prefix + "_tree_tip_map.tsv", tip_map,
              ["Tree_label", "Orthogroup", "Species", "Group", "Protein_ID", "Strict_candidate_KOs"])
    write_tsv(prefix + "_orthogroup_fasta_audit.tsv", fasta_audit,
              ["Orthogroup", "Fasta_file", "Expected_members", "Fasta_records", "Mapped_records", "Status"])
    write_tsv(prefix + "_conflicts.tsv", conflicts, ["Item", "Reason", "Detail"])
    failures = []
    if any(x["Status"] != "PASS" for x in fasta_audit):
        failures.append("ORTHOGROUP_FASTA_MEMBERSHIP_MISMATCH")
    if conflicts:
        failures.append("SEQUENCE_MAPPING_CONFLICTS")
    not_ready = sum(x["Ready_for_tree"] != "YES" for x in manifest)
    ready_count = len(manifest) - not_ready
    if ready_count == 0:
        failures.append("NO_ORTHOGROUPS_TREE_READY")
    qc_failures = list(failures)
    if not_ready:
        qc_failures.append("SOME_ORTHOGROUPS_DOCUMENTED_AS_NOT_TREE_READY")
    qc = [{"Metric": "Run_status", "Value": "PASS" if not qc_failures else "REVIEW_REQUIRED"},
          {"Metric": "QC_failures", "Value": ";".join(qc_failures) or "NONE"},
          {"Metric": "Strict_KO_Orthogroup_pairs", "Value": len(candidate_summary)},
          {"Metric": "Unique_Orthogroups", "Value": len(ogs)},
          {"Metric": "Orthogroup_FASTAs_mapped", "Value": sum(x["Status"] == "PASS" for x in fasta_audit)},
          {"Metric": "Orthogroup_FASTAs_expected", "Value": len(ogs)},
          {"Metric": "Gene_trees_ready", "Value": ready_count},
          {"Metric": "Orthogroups_not_tree_ready_documented", "Value": not_ready},
          {"Metric": "Sequence_records_QCed", "Value": len(qc_rows)},
          {"Metric": "Candidate_records_tree_eligible", "Value": sum(x["Candidate_proteins_tree_eligible"] for x in candidate_summary)},
          {"Metric": "Conflict_rows", "Value": len(conflicts)},
          {"Metric": "Interpretation", "Value": "candidate_placement_context_not_causal_coevolution_or_gene_loss_proof"}]
    write_tsv(prefix + "_run_qc.tsv", qc, ["Metric", "Value"])
    write_tsv(prefix + "_analysis_parameters.tsv",
              [{"Parameter": "Candidate_source", "Value": "unique strict candidates mapped to Orthogroups"},
               {"Parameter": "Tree_unit", "Value": "one tree per unique Orthogroup; KO mappings retained in pair summary"},
               {"Parameter": "Fragment_filter", "Value": f"exclude length < {a.min_length_fraction} x Orthogroup median"},
               {"Parameter": "Minimum_sequences_for_tree", "Value": a.min_sequences},
               {"Parameter": "Copy_policy", "Value": "retain all valid Orthogroup members; do not collapse paralogs"}],
              ["Parameter", "Value"])
    for row in qc:
        print(f"{row['Metric']}\t{row['Value']}", file=sys.stderr)
    print("[5/5] Preparation complete", file=sys.stderr, flush=True)
    if failures:
        raise RuntimeError("Strict candidate tree preparation requires review: " + ";".join(failures))


if __name__ == "__main__":
    main()
