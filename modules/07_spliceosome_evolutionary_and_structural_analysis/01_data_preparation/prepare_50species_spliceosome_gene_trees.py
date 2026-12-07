#!/usr/bin/env python3
"""Prepare auditable protein inputs for priority spliceosome gene trees."""

import argparse
import csv
import gzip
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path


SPECIES_ALIASES = {
    "EcanG6": "EcG6", "EgraG1": "EgG1", "EgraG3": "EgG3",
    "Tpis": "Tpi", "Drer_protein1": "Drer",
}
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
        for r in rows:
            w.writerow({k: r.get(k, "NA") if r.get(k, "NA") not in (None, "") else "NA" for k in fields})


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--candidate-orthogroups", required=True)
    p.add_argument("--orthogroups", required=True)
    p.add_argument("--orthogroup-sequences", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--components", default="SF3B1,SNRNP70,SF1,U2AF2")
    p.add_argument("--min-length-ratio", type=float, default=0.50)
    p.add_argument("--max-length-ratio", type=float, default=2.00)
    p.add_argument("--min-tree-sequences", type=int, default=20)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--output-prefix", required=True)
    return p.parse_args()


def require(rows, fields, label):
    if not rows:
        raise RuntimeError(f"No rows in {label}")
    missing = set(fields) - set(rows[0])
    if missing:
        raise RuntimeError(f"{label} missing columns: {sorted(missing)}")


def normalize_species_column(raw, species):
    x = raw.strip()
    if x in species:
        return x
    if x in SPECIES_ALIASES and SPECIES_ALIASES[x] in species:
        return SPECIES_ALIASES[x]
    x = re.sub(r"_protein\d*$", "", x)
    x = SPECIES_ALIASES.get(x, x)
    return x if x in species else None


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


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if str(path).lower().endswith(".gz") else open(path, encoding="utf-8", errors="replace")


def read_fasta(path):
    records = []
    header, seq = None, []
    with open_text(path) as h:
        for line in h:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header, seq = line[1:].strip(), []
            elif header is None:
                raise RuntimeError(f"Sequence before FASTA header: {path}")
            else:
                seq.append("".join(line.split()))
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def safe_label(component, species, index):
    return f"{component}__{species}__copy{index:02d}"


def main():
    a = parse_args()
    if not 0 < a.min_length_ratio < 1 or a.max_length_ratio <= 1:
        raise ValueError("Require 0 < min-length-ratio < 1 < max-length-ratio")
    components = [x.strip() for x in a.components.split(",") if x.strip()]
    if len(components) != len(set(components)):
        raise RuntimeError("Duplicate component in --components")

    meta = read_tsv(a.species_meta)
    require(meta, {"Species", "Group"}, "species metadata")
    species_order = [r["Species"].strip() for r in meta]
    species_group = {r["Species"].strip(): r["Group"].strip() for r in meta}

    candidates = read_tsv(a.candidate_orthogroups)
    require(candidates, {"Component", "Candidate_rank", "Orthogroup", "Candidate_status"}, "candidate orthogroups")
    selected = {}
    conflicts = []
    for component in components:
        rows = [r for r in candidates if r["Component"] == component and r["Candidate_rank"] == "1"]
        if len(rows) != 1:
            conflicts.append({"Component": component, "Item": "candidate_table", "Reason": "TOP_CANDIDATE_NOT_UNIQUE", "Detail": str(len(rows))})
        else:
            selected[component] = rows[0]["Orthogroup"]

    print("[1/4] Loading selected Orthogroup membership", file=sys.stderr, flush=True)
    wanted_ogs = set(selected.values())
    og_members = {}
    protein_owner = {}
    with Path(a.orthogroups).expanduser().open(encoding="utf-8-sig", errors="replace", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        if not reader.fieldnames or reader.fieldnames[0] != "Orthogroup":
            raise RuntimeError("Orthogroups.tsv must start with Orthogroup")
        colmap = {}
        for col in reader.fieldnames[1:]:
            sp = normalize_species_column(col, set(species_order))
            if sp is None:
                conflicts.append({"Component": "ALL", "Item": col, "Reason": "UNRESOLVED_SPECIES_COLUMN", "Detail": ""})
            else:
                colmap[col] = sp
        for row in reader:
            og = row["Orthogroup"].strip()
            if og not in wanted_ogs:
                continue
            members = defaultdict(list)
            for col, sp in colmap.items():
                for protein in [x.strip() for x in (row.get(col) or "").split(",") if x.strip()]:
                    members[sp].append(protein)
                    for v in id_variants(protein):
                        if v in protein_owner and protein_owner[v] != (og, sp, protein):
                            conflicts.append({"Component": "ALL", "Item": v, "Reason": "AMBIGUOUS_PROTEIN_ID_VARIANT", "Detail": f"{protein_owner[v]} versus {(og, sp, protein)}"})
                        protein_owner[v] = (og, sp, protein)
            og_members[og] = members
    missing_ogs = wanted_ogs - set(og_members)
    for og in sorted(missing_ogs):
        conflicts.append({"Component": "ALL", "Item": og, "Reason": "ORTHOGROUP_NOT_FOUND", "Detail": ""})

    print("[2/4] Reading OrthoFinder Orthogroup_Sequences FASTAs", file=sys.stderr, flush=True)
    seq_root = Path(a.orthogroup_sequences).expanduser()
    sequence_by_member = {}
    fasta_audit = []
    for component, og in selected.items():
        options = [seq_root / f"{og}.fa", seq_root / f"{og}.faa", seq_root / f"{og}.fasta", seq_root / f"{og}.fa.gz"]
        found = [p for p in options if p.is_file() and p.stat().st_size > 0]
        if len(found) != 1:
            conflicts.append({"Component": component, "Item": og, "Reason": "ORTHOGROUP_FASTA_NOT_UNIQUE", "Detail": ";".join(str(x) for x in found)})
            continue
        records = read_fasta(found[0])
        mapped = 0
        for header, seq in records:
            matches = set()
            for v in id_variants(header):
                if v in protein_owner and protein_owner[v][0] == og:
                    matches.add(protein_owner[v])
            if len(matches) != 1:
                conflicts.append({"Component": component, "Item": header, "Reason": "FASTA_HEADER_MAPPING_FAILED_OR_AMBIGUOUS", "Detail": str(len(matches))})
                continue
            _, sp, protein = next(iter(matches))
            sequence_by_member[(og, sp, protein)] = seq
            mapped += 1
        expected = sum(len(x) for x in og_members.get(og, {}).values())
        fasta_audit.append({"Component": component, "Orthogroup": og, "Fasta_file": str(found[0]), "Expected_members": expected, "Fasta_records": len(records), "Mapped_records": mapped, "Mapping_fraction": mapped/expected if expected else 0})

    print("[3/4] Protein integrity and length QC", file=sys.stderr, flush=True)
    raw = []
    for component, og in selected.items():
        for sp in species_order:
            for protein in og_members.get(og, {}).get(sp, []):
                seq0 = sequence_by_member.get((og, sp, protein))
                if seq0 is None:
                    conflicts.append({"Component": component, "Item": protein, "Reason": "EXPECTED_SEQUENCE_MISSING", "Detail": sp})
                    continue
                seq = "".join(seq0.split()).upper()
                terminal_stop = seq.endswith("*")
                seq = seq.rstrip("*")
                internal_stop = "*" in seq
                invalid = "".join(sorted(set(seq) - VALID_AA))
                raw.append({"Component": component, "Orthogroup": og, "Species": sp, "Group": species_group[sp], "Protein_ID": protein, "Sequence": seq, "Length_aa": len(seq), "Terminal_stop_removed": "YES" if terminal_stop else "NO", "Internal_stop": "YES" if internal_stop else "NO", "Invalid_characters": invalid or "NONE"})

    medians = {}
    for component in components:
        lengths = [r["Length_aa"] for r in raw if r["Component"] == component and r["Internal_stop"] == "NO" and r["Invalid_characters"] == "NONE"]
        medians[component] = statistics.median(lengths) if lengths else None

    qc_rows, header_rows, manifests = [], [], []
    outdir = Path(a.output_dir).expanduser()
    fasta_dir = outdir / "candidate_fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    for component in components:
        comp = [r for r in raw if r["Component"] == component]
        median_len = medians.get(component)
        by_sp_counter = defaultdict(int)
        included = []
        for r in comp:
            ratio = r["Length_aa"]/median_len if median_len else None
            if r["Internal_stop"] == "YES":
                status = "EXCLUDE_INTERNAL_STOP"
            elif r["Invalid_characters"] != "NONE":
                status = "EXCLUDE_INVALID_CHARACTER"
            elif ratio is None:
                status = "EXCLUDE_NO_MEDIAN"
            elif ratio < a.min_length_ratio:
                status = "EXCLUDE_SHORT_FRAGMENT"
            elif ratio > a.max_length_ratio:
                status = "EXCLUDE_LONG_OUTLIER"
            else:
                status = "INCLUDE_GENE_TREE"
            by_sp_counter[r["Species"]] += 1
            label = safe_label(component, r["Species"], by_sp_counter[r["Species"]])
            q = {k: r[k] for k in ["Component", "Orthogroup", "Species", "Group", "Protein_ID", "Length_aa", "Terminal_stop_removed", "Internal_stop", "Invalid_characters"]}
            q.update({"Component_median_length_aa": median_len, "Length_ratio_to_component_median": ratio, "Sequence_QC_status": status, "Tree_label": label})
            qc_rows.append(q)
            if status == "INCLUDE_GENE_TREE":
                included.append((label, r["Sequence"]))
                header_rows.append({"Component": component, "Orthogroup": r["Orthogroup"], "Tree_label": label, "Species": r["Species"], "Group": r["Group"], "Protein_ID": r["Protein_ID"]})
        fasta_path = fasta_dir / f"{component}.{selected.get(component, 'NA')}.gene_tree_input.faa"
        with fasta_path.open("w", encoding="ascii", newline="\n") as h:
            for label, seq in included:
                h.write(f">{label}\n")
                for i in range(0, len(seq), 60):
                    h.write(seq[i:i+60] + "\n")
        groups_present = {r["Group"] for r in qc_rows if r["Component"] == component and r["Sequence_QC_status"] == "INCLUDE_GENE_TREE"}
        manifests.append({"Component": component, "Orthogroup": selected.get(component, "NA"), "Input_fasta": str(fasta_path), "Sequences_included": len(included), "Species_included": len({r['Species'] for r in qc_rows if r['Component'] == component and r['Sequence_QC_status'] == 'INCLUDE_GENE_TREE'}), "Cestoda_included": sum(r["Group"] == "Cestoda" and r["Sequence_QC_status"] == "INCLUDE_GENE_TREE" for r in qc_rows if r["Component"] == component), "Trematoda_included": sum(r["Group"] == "Trematoda" and r["Sequence_QC_status"] == "INCLUDE_GENE_TREE" for r in qc_rows if r["Component"] == component), "Groups_present": ";".join(sorted(groups_present)), "Ready_for_gene_tree": "YES" if len(included) >= a.min_tree_sequences and {"Cestoda", "Trematoda"} <= groups_present else "NO"})

    print("[4/4] Writing preparation outputs", file=sys.stderr, flush=True)
    write_tsv(a.output_prefix + "_sequence_qc.tsv", qc_rows, ["Component", "Orthogroup", "Species", "Group", "Protein_ID", "Length_aa", "Component_median_length_aa", "Length_ratio_to_component_median", "Terminal_stop_removed", "Internal_stop", "Invalid_characters", "Sequence_QC_status", "Tree_label"])
    write_tsv(a.output_prefix + "_header_map.tsv", header_rows, ["Component", "Orthogroup", "Tree_label", "Species", "Group", "Protein_ID"])
    write_tsv(a.output_prefix + "_gene_tree_manifest.tsv", manifests, ["Component", "Orthogroup", "Input_fasta", "Sequences_included", "Species_included", "Cestoda_included", "Trematoda_included", "Groups_present", "Ready_for_gene_tree"])
    write_tsv(a.output_prefix + "_orthogroup_fasta_audit.tsv", fasta_audit, ["Component", "Orthogroup", "Fasta_file", "Expected_members", "Fasta_records", "Mapped_records", "Mapping_fraction"])
    write_tsv(a.output_prefix + "_conflicts.tsv", conflicts, ["Component", "Item", "Reason", "Detail"])

    failures = []
    if len(selected) != len(components):
        failures.append("not_all_requested_components_have_unique_top_candidate")
    if any(float(r["Mapping_fraction"]) < .98 for r in fasta_audit):
        failures.append("orthogroup_fasta_mapping_below_98_percent")
    if any(r["Ready_for_gene_tree"] != "YES" for r in manifests):
        failures.append("one_or_more_components_not_ready_for_gene_tree")
    run_qc = [
        {"Metric": "Requested_components", "Value": len(components)},
        {"Metric": "Selected_top_orthogroups", "Value": len(selected)},
        {"Metric": "Protein_records_QCed", "Value": len(qc_rows)},
        {"Metric": "Proteins_included_in_gene_trees", "Value": sum(r["Sequence_QC_status"] == "INCLUDE_GENE_TREE" for r in qc_rows)},
        {"Metric": "Proteins_excluded_as_fragments_or_invalid", "Value": sum(r["Sequence_QC_status"] != "INCLUDE_GENE_TREE" for r in qc_rows)},
        {"Metric": "Components_ready_for_gene_tree", "Value": sum(r["Ready_for_gene_tree"] == "YES" for r in manifests)},
        {"Metric": "Conflict_rows", "Value": len(conflicts)},
        {"Metric": "QC_failures", "Value": ";".join(failures) if failures else "NONE"},
        {"Metric": "Run_status", "Value": "PASS" if not failures else "REVIEW_REQUIRED"},
    ]
    write_tsv(a.output_prefix + "_run_qc.tsv", run_qc, ["Metric", "Value"])
    write_tsv(a.output_prefix + "_analysis_parameters.tsv", [
        {"Parameter": "Components", "Value": ",".join(components)},
        {"Parameter": "Minimum_length_ratio", "Value": a.min_length_ratio},
        {"Parameter": "Maximum_length_ratio", "Value": a.max_length_ratio},
        {"Parameter": "Minimum_tree_sequences", "Value": a.min_tree_sequences},
        {"Parameter": "Candidate_selection", "Value": "Candidate_rank=1 from audited orthogroups"},
        {"Parameter": "Tree_input_policy", "Value": "Exclude internal stops, invalid amino acids, and severe length outliers; retain all other paralogs"},
    ], ["Parameter", "Value"])
    for r in run_qc:
        print(f"{r['Metric']}\t{r['Value']}", file=sys.stderr)
    if failures:
        raise RuntimeError("Spliceosome gene-tree preparation requires review: " + "; ".join(failures))


if __name__ == "__main__":
    main()
