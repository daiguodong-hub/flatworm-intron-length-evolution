#!/usr/bin/env python3
"""Build 50-species ancestral-state reconstruction inputs.

The script consumes the nested MAIN and ALL_STRICT site manifests, the focal
site state/median matrices, species metadata, and a rooted species tree whose
tip names already match species codes.  It produces, for both datasets:

* binary intron presence/absence matrices and PHYLIP character alignments;
* three-state length matrices and PHYLIP alignments (P34, P73, OTHER);
* auditable site maps, state summaries, and class counts;
* a named 50-species tree and internal-node map;
* ready-to-run IQ-TREE ASR shell scripts.

Absence is never encoded as OTHER length.  Unknown/orthogroup-absent states
are missing for presence, while absence and unresolved present lengths are
missing for the conditional length model.

Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import sys
from collections import Counter, defaultdict


META = [
    "Homologous_site_ID",
    "Orthogroup",
    "Alignment_position",
    "Intron_phase",
    "Homology_confidence",
]

MANIFEST_REQUIRED = META + [
    "Overlap_class",
    "Target_set",
    "Tier_signature",
    "All_strict",
    "Main_analysis",
    "ASR_priority",
    "Selection_uses_multi_outgroup_evidence",
]

EXPECTED_CLASSES = {
    "TREM34_ONLY",
    "CEST34_ONLY",
    "CEST73_ONLY",
    "TREM34_CEST34_SHARED",
    "TREM34_CEST73_DIVERGENT",
}

PRESENT_STATES = {
    "PEAK34",
    "PEAK73",
    "SHORT_OTHER",
    "INTERMEDIATE",
    "LONG_OTHER",
    "AMBIGUOUS",
    "PRESENT_NO_LENGTH",
}
RESOLVED_STATES = {
    "PEAK34",
    "PEAK73",
    "SHORT_OTHER",
    "INTERMEDIATE",
    "LONG_OTHER",
}
MISSING_PRESENCE_STATES = {"UNKNOWN", "OG_ABSENT"}
VALID_STATES = PRESENT_STATES | MISSING_PRESENCE_STATES | {"ABSENT"}

LENGTH3 = {
    "PEAK34": "P34",
    "PEAK73": "P73",
    "SHORT_OTHER": "OTHER",
    "INTERMEDIATE": "OTHER",
    "LONG_OTHER": "OTHER",
}
PRESENCE_PHY = {"0": "0", "1": "1", "NA": "?"}
LENGTH3_PHY = {"P34": "0", "P73": "1", "OTHER": "2", "NA": "?"}


class Node:
    def __init__(self, name="", length=None, children=None):
        self.name = name
        self.length = length
        self.children = children or []
        self.descendants = set()
        self.asr_name = ""


class NewickParser:
    def __init__(self, text):
        self.text = text.strip()
        self.pos = 0

    def peek(self):
        return self.text[self.pos] if self.pos < len(self.text) else ""

    def skip_space(self):
        while self.pos < len(self.text) and self.text[self.pos].isspace():
            self.pos += 1

    def parse(self):
        root = self.parse_subtree()
        self.skip_space()
        if self.peek() == ";":
            self.pos += 1
        self.skip_space()
        if self.pos != len(self.text):
            raise RuntimeError(f"Unexpected Newick content at character {self.pos + 1}")
        return root

    def parse_subtree(self):
        self.skip_space()
        if self.peek() == "(":
            self.pos += 1
            children = [self.parse_subtree()]
            while True:
                self.skip_space()
                if self.peek() == ",":
                    self.pos += 1
                    children.append(self.parse_subtree())
                elif self.peek() == ")":
                    self.pos += 1
                    break
                else:
                    raise RuntimeError("Expected ',' or ')' in Newick")
            return Node(name=self.parse_label(), length=self.parse_length(), children=children)
        name = self.parse_label()
        if not name:
            raise RuntimeError("Blank terminal in Newick")
        return Node(name=name, length=self.parse_length(), children=[])

    def parse_label(self):
        self.skip_space()
        start = self.pos
        while self.pos < len(self.text) and self.text[self.pos] not in "(),:;":
            if self.text[self.pos].isspace():
                break
            self.pos += 1
        return self.text[start:self.pos]

    def parse_length(self):
        self.skip_space()
        if self.peek() != ":":
            return None
        self.pos += 1
        self.skip_space()
        start = self.pos
        while self.pos < len(self.text) and self.text[self.pos] not in ",);":
            if self.text[self.pos].isspace():
                break
            self.pos += 1
        token = self.text[start:self.pos]
        try:
            value = float(token)
        except ValueError:
            raise RuntimeError(f"Invalid branch length: {token}")
        if not math.isfinite(value) or value < 0:
            raise RuntimeError(f"Invalid branch length: {token}")
        return value


def parse_args():
    parser = argparse.ArgumentParser(description="Build 50-species ASR matrices and IQ-TREE inputs")
    parser.add_argument("--main-sites", required=True)
    parser.add_argument("--all-strict-sites", required=True)
    parser.add_argument("--state-matrix", required=True)
    parser.add_argument("--median-matrix", required=True)
    parser.add_argument("--species-meta", required=True)
    parser.add_argument("--tree", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--outgroup", default="Drer")
    parser.add_argument("--seed", type=int, default=20260908)
    return parser.parse_args()


def read_tsv(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise RuntimeError(f"Empty TSV: {path}")
        return list(reader.fieldnames), list(reader)


def write_tsv(path, fields, rows):
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def require_columns(path, fields, required):
    missing = [column for column in required if column not in fields]
    if missing:
        raise RuntimeError(f"Missing columns in {path}: {', '.join(missing)}")


def index_unique(path, rows):
    result = {}
    for line_no, row in enumerate(rows, 2):
        site = (row.get("Homologous_site_ID") or "").strip()
        if not site:
            raise RuntimeError(f"Blank site ID at {path}:{line_no}")
        if site in result:
            raise RuntimeError(f"Duplicate site ID in {path}: {site}")
        result[site] = row
    return result


def read_species_meta(path):
    fields, rows = read_tsv(path)
    require_columns(path, fields, ["Species", "Group"])
    species = []
    groups = {}
    for line_no, row in enumerate(rows, 2):
        sp = (row.get("Species") or "").strip()
        group = (row.get("Group") or "").strip()
        if not sp or not group or sp in groups:
            raise RuntimeError(f"Blank or duplicate species at {path}:{line_no}: {sp}")
        species.append(sp)
        groups[sp] = group
    return species, groups


def validate_manifests(main_path, strict_path):
    main_fields, main_rows = read_tsv(main_path)
    strict_fields, strict_rows = read_tsv(strict_path)
    require_columns(main_path, main_fields, MANIFEST_REQUIRED)
    require_columns(strict_path, strict_fields, MANIFEST_REQUIRED)
    main_index = index_unique(main_path, main_rows)
    strict_index = index_unique(strict_path, strict_rows)

    for row in strict_rows:
        if row["All_strict"] != "YES":
            raise RuntimeError("ALL_STRICT manifest contains a row not marked All_strict=YES")
        if row["Selection_uses_multi_outgroup_evidence"] != "NO":
            raise RuntimeError("Site selection unexpectedly uses multi-outgroup origin evidence")
        if row["Overlap_class"] not in EXPECTED_CLASSES:
            raise RuntimeError(f"Unexpected overlap class: {row['Overlap_class']}")
    for row in main_rows:
        if row["All_strict"] != "YES" or row["Main_analysis"] != "YES":
            raise RuntimeError("MAIN manifest contains a row not marked MAIN and ALL_STRICT")
        if row["ASR_priority"] != "MAIN":
            raise RuntimeError("MAIN manifest contains ASR_priority other than MAIN")
    if not set(main_index).issubset(strict_index):
        raise RuntimeError("MAIN site IDs are not a subset of ALL_STRICT")
    for site, row in main_index.items():
        for column in MANIFEST_REQUIRED:
            if row.get(column) != strict_index[site].get(column):
                raise RuntimeError(f"MAIN/ALL_STRICT metadata mismatch: {site}, {column}")
    return main_fields, main_rows, strict_fields, strict_rows


def presence_state(original):
    if original in PRESENT_STATES:
        return "1"
    if original == "ABSENT":
        return "0"
    if original in MISSING_PRESENCE_STATES:
        return "NA"
    raise RuntimeError(f"Unexpected intron state: {original}")


def parse_median(value):
    token = (value or "").strip()
    if token in {"", ".", "NA", "N/A", "None", "null"}:
        return None
    try:
        result = float(token)
    except ValueError:
        raise RuntimeError(f"Invalid median length: {value}")
    if not math.isfinite(result) or result <= 0:
        raise RuntimeError(f"Invalid median length: {value}")
    return result


def compute_descendants(node, tip_names):
    if not node.children:
        if node.name in tip_names:
            raise RuntimeError(f"Duplicate tree tip: {node.name}")
        tip_names.add(node.name)
        node.descendants = {node.name}
        return node.descendants
    result = set()
    for child in node.children:
        result.update(compute_descendants(child, tip_names))
    node.descendants = result
    return result


def format_length(value):
    return "" if value is None else f":{value:.10g}"


def serialize_named_tree(node, is_root=False):
    if node.children:
        body = "(" + ",".join(serialize_named_tree(child) for child in node.children) + ")"
        body += node.asr_name
    else:
        body = node.name
    if not is_root:
        body += format_length(node.length)
    return body


def assign_node_names(root, species, species_group, outgroup):
    all_species = set(species)
    grouped = defaultdict(set)
    for sp, group in species_group.items():
        grouped[group].add(sp)

    cestoda = grouped["Cestoda"]
    trematoda = grouped["Trematoda"]
    monogenea = grouped["Monogenea"]
    flatworm_groups = ("Cestoda", "Trematoda", "Monogenea", "Rhabditophora", "Macrostomorpha")
    flatworms = set().union(*(grouped[name] for name in flatworm_groups))
    neodermata = cestoda | trematoda | monogenea
    parasite_pair = cestoda | trematoda
    protostomes = all_species - {outgroup}

    special = {
        frozenset(all_species): ("ROOT_BILATERIA_SAMPLED", "Root of sampled Bilateria"),
        frozenset(protostomes): ("ANC_PROTOSTOMIA_SAMPLED", "Ancestor of sampled protostomes"),
        frozenset(grouped["Nematoda"]): ("ANC_NEMATODA", "Nematoda crown ancestor"),
        frozenset(cestoda): ("ANC_CESTODA", "Cestoda crown ancestor"),
        frozenset(trematoda): ("ANC_TREMATODA", "Trematoda crown ancestor"),
        frozenset(parasite_pair): (
            "ANC_CESTODA_TREMATODA",
            "Common ancestor of sampled Cestoda and Trematoda",
        ),
        frozenset(neodermata): ("ANC_NEODERMATA", "Sampled Neodermata ancestor"),
        frozenset(flatworms): (
            "ANC_PLATYHELMINTHES_SAMPLED",
            "Ancestor of sampled Platyhelminthes",
        ),
        frozenset(grouped["Rhabditophora"]): (
            "ANC_FREE_LIVING_RHABDITOPHORA_SAMPLED",
            "Ancestor of sampled free-living rhabditophorans",
        ),
        frozenset(grouped["Macrostomorpha"]): (
            "ANC_MACROSTOMORPHA",
            "Macrostomorpha sampled ancestor",
        ),
    }

    internal = []
    def gather(node):
        if node.children:
            internal.append(node)
            for child in node.children:
                gather(child)
    gather(root)

    rows = []
    used = set()
    generic = 1
    for node in internal:
        key = frozenset(node.descendants)
        if key in special:
            name, label = special[key]
        else:
            while f"NODE_{generic:03d}" in used:
                generic += 1
            name = f"NODE_{generic:03d}"
            label = "Other internal node"
            generic += 1
        if name in used:
            raise RuntimeError(f"Duplicate assigned node name: {name}")
        used.add(name)
        node.asr_name = name
        rows.append(
            {
                "Node": name,
                "Biological_label": label,
                "Descendant_species_count": len(node.descendants),
                "Descendant_species": "|".join(sorted(node.descendants)),
            }
        )

    required = {
        "ROOT_BILATERIA_SAMPLED",
        "ANC_PROTOSTOMIA_SAMPLED",
        "ANC_CESTODA",
        "ANC_TREMATODA",
        "ANC_CESTODA_TREMATODA",
    }
    missing = sorted(required - used)
    if missing:
        raise RuntimeError(
            "Species tree lacks essential focal clade(s): " + ",".join(missing)
        )
    return rows, used


def write_phylip(path, species, sequences):
    lengths = {len(value) for value in sequences.values()}
    if len(lengths) != 1:
        raise RuntimeError("Inconsistent PHYLIP sequence lengths")
    site_count = next(iter(lengths))
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write(f"{len(species)} {site_count}\n")
        for sp in species:
            handle.write(f"{sp} {sequences[sp]}\n")


def character_stats(sequences, species, site_count):
    missing_cells = 0
    constant = 0
    variable = 0
    informative = 0
    all_missing = 0
    for index in range(site_count):
        values = [sequences[sp][index] for sp in species]
        missing_cells += values.count("?")
        counts = Counter(value for value in values if value != "?")
        if not counts:
            all_missing += 1
        elif len(counts) == 1:
            constant += 1
        else:
            variable += 1
            if sum(count >= 2 for count in counts.values()) >= 2:
                informative += 1
    if all_missing:
        raise RuntimeError(f"Found {all_missing} all-missing characters")
    total_cells = len(species) * site_count
    return {
        "Total_cells": total_cells,
        "Missing_cells": missing_cells,
        "Missing_fraction": f"{missing_cells / total_cells:.8f}",
        "Constant_sites": constant,
        "Variable_sites": variable,
        "Parsimony_informative_sites": informative,
        "All_missing_sites": all_missing,
    }


def build_dataset(label, manifest_rows, manifest_fields, species, state_index, median_index, out_prefix):
    matrix_meta = MANIFEST_REQUIRED
    matrix_fields = matrix_meta + species
    site_map_fields = ["Site_number"] + manifest_fields
    site_map_rows = []
    presence_rows = []
    length_rows = []
    pseq = {sp: [] for sp in species}
    lseq = {sp: [] for sp in species}
    class_counts = Counter()
    state_counts = Counter()

    for site_number, manifest in enumerate(manifest_rows, 1):
        site = manifest["Homologous_site_ID"]
        if site not in state_index or site not in median_index:
            raise RuntimeError(f"Selected site missing from state/median matrix: {site}")
        state_row = state_index[site]
        median_row = median_index[site]
        for column in META:
            if manifest[column] != state_row[column] or manifest[column] != median_row[column]:
                raise RuntimeError(f"Metadata mismatch at {site}: {column}")

        base = {column: manifest.get(column, "NA") for column in matrix_meta}
        prow = dict(base)
        lrow = dict(base)
        site_map = {"Site_number": site_number, **manifest}
        site_map_rows.append(site_map)

        for sp in species:
            original = (state_row.get(sp) or "").strip()
            if original not in VALID_STATES:
                raise RuntimeError(f"Invalid state at {site}/{sp}: {original}")
            median = parse_median(median_row.get(sp))
            if original in RESOLVED_STATES and median is None:
                raise RuntimeError(f"Resolved state lacks median at {site}/{sp}: {original}")
            if original in {"ABSENT", "UNKNOWN", "OG_ABSENT"} and median is not None:
                raise RuntimeError(f"Median exists for non-present state at {site}/{sp}: {original}")

            p = presence_state(original)
            length3 = LENGTH3.get(original, "NA")
            prow[sp] = p
            lrow[sp] = length3
            pseq[sp].append(PRESENCE_PHY[p])
            lseq[sp].append(LENGTH3_PHY[length3])
            state_counts[("Original", original)] += 1
            state_counts[("Presence", p)] += 1
            state_counts[("Length3", length3)] += 1

        presence_rows.append(prow)
        length_rows.append(lrow)
        class_counts[manifest["Overlap_class"]] += 1

    write_tsv(out_prefix + f"_{label}_site_map.tsv", site_map_fields, site_map_rows)
    write_tsv(out_prefix + f"_{label}_presence_matrix.tsv", matrix_fields, presence_rows)
    write_tsv(out_prefix + f"_{label}_length3_matrix.tsv", matrix_fields, length_rows)
    pstrings = {sp: "".join(values) for sp, values in pseq.items()}
    lstrings = {sp: "".join(values) for sp, values in lseq.items()}
    write_phylip(out_prefix + f"_{label}_presence.phy", species, pstrings)
    write_phylip(out_prefix + f"_{label}_length3.phy", species, lstrings)

    qc_rows = []
    for trait, sequences in (("presence", pstrings), ("length3", lstrings)):
        row = {
            "Dataset": label,
            "Trait": trait,
            "Species_count": len(species),
            "Site_count": len(manifest_rows),
        }
        row.update(character_stats(sequences, species, len(manifest_rows)))
        qc_rows.append(row)
    class_rows = [
        {"Dataset": label, "Overlap_class": cls, "Site_count": class_counts[cls]}
        for cls in sorted(EXPECTED_CLASSES)
    ]
    count_rows = [
        {"Dataset": label, "Character": character, "State": state, "Cell_count": count}
        for (character, state), count in sorted(state_counts.items())
    ]
    return qc_rows, class_rows, count_rows


def write_iqtree_script(out_prefix, tree_path, seed):
    directory = os.path.dirname(os.path.abspath(out_prefix))
    prefix = os.path.basename(out_prefix)
    tree = os.path.basename(tree_path)
    path = out_prefix + "_run_iqtree_asr.sh"
    body = f'''#!/usr/bin/env bash
set -euo pipefail
IQTREE_BIN="${{IQTREE_BIN:-iqtree2}}"
THREADS="${{THREADS:-AUTO}}"

if ! command -v "${{IQTREE_BIN}}" >/dev/null 2>&1; then
  echo "ERROR: cannot find ${{IQTREE_BIN}}" >&2
  exit 127
fi

cd {directory!r}

for DATASET in main all_strict; do
  "${{IQTREE_BIN}}" -s "{prefix}_${{DATASET}}_presence.phy" -st BIN \\
    -m MFP -mset JC2,GTR2 -mfreq FQ,F,FO -mrate E,G,R \\
    -te "{tree}" -keep-ident -asr -asr-min 0.70 \\
    -nt "${{THREADS}}" -seed {seed} \\
    -pre "{prefix}_${{DATASET}}_presence_asr"

  "${{IQTREE_BIN}}" -s "{prefix}_${{DATASET}}_length3.phy" -st MORPH \\
    -m MFP -mset MK,GTRX -mfreq FQ,F,FO -mrate E,G,R \\
    -te "{tree}" -keep-ident -asr -asr-min 0.70 \\
    -nt "${{THREADS}}" -seed {seed} \\
    -pre "{prefix}_${{DATASET}}_length3_asr"
done
'''
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write(body)
    try:
        os.chmod(path, 0o755)
    except OSError:
        pass
    return path


def main():
    args = parse_args()
    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)

    species, species_group = read_species_meta(args.species_meta)
    main_fields, main_rows, strict_fields, strict_rows = validate_manifests(
        args.main_sites, args.all_strict_sites
    )

    state_fields, state_rows = read_tsv(args.state_matrix)
    median_fields, median_rows = read_tsv(args.median_matrix)
    require_columns(args.state_matrix, state_fields, META + species)
    require_columns(args.median_matrix, median_fields, META + species)
    if [field for field in state_fields if field not in META] != species:
        raise RuntimeError("State-matrix species order differs from species metadata")
    if [field for field in median_fields if field not in META] != species:
        raise RuntimeError("Median-matrix species order differs from species metadata")
    state_index = index_unique(args.state_matrix, state_rows)
    median_index = index_unique(args.median_matrix, median_rows)

    with open(args.tree, encoding="utf-8-sig") as handle:
        root = NewickParser(handle.read()).parse()
    tree_tips = set()
    compute_descendants(root, tree_tips)
    if tree_tips != set(species):
        raise RuntimeError(
            "Tree/matrix mismatch. Missing={}, extra={}".format(
                ",".join(sorted(set(species) - tree_tips)) or "NONE",
                ",".join(sorted(tree_tips - set(species))) or "NONE",
            )
        )
    if len(root.children) != 2 or not any(
        not child.children and child.name == args.outgroup for child in root.children
    ):
        raise RuntimeError(f"Tree root does not directly separate outgroup {args.outgroup}")

    node_rows, named_nodes = assign_node_names(root, species, species_group, args.outgroup)
    named_tree = args.out_prefix + "_named_tree.nwk"
    with open(named_tree, "w", encoding="utf-8", newline="") as handle:
        handle.write(serialize_named_tree(root, is_root=True) + ";\n")
    write_tsv(
        args.out_prefix + "_node_map.tsv",
        ["Node", "Biological_label", "Descendant_species_count", "Descendant_species"],
        node_rows,
    )

    all_qc = []
    all_classes = []
    all_states = []
    for label, rows, fields in (
        ("main", main_rows, main_fields),
        ("all_strict", strict_rows, strict_fields),
    ):
        qc, classes, states = build_dataset(
            label, rows, fields, species, state_index, median_index, args.out_prefix
        )
        all_qc.extend(qc)
        all_classes.extend(classes)
        all_states.extend(states)

    write_tsv(
        args.out_prefix + "_input_qc.tsv",
        [
            "Dataset", "Trait", "Species_count", "Site_count", "Total_cells",
            "Missing_cells", "Missing_fraction", "Constant_sites", "Variable_sites",
            "Parsimony_informative_sites", "All_missing_sites",
        ],
        all_qc,
    )
    write_tsv(
        args.out_prefix + "_class_counts.tsv",
        ["Dataset", "Overlap_class", "Site_count"],
        all_classes,
    )
    write_tsv(
        args.out_prefix + "_state_counts.tsv",
        ["Dataset", "Character", "State", "Cell_count"],
        all_states,
    )

    iqtree_script = write_iqtree_script(args.out_prefix, named_tree, args.seed)
    parameters = [
        {"Parameter": "Main_sites", "Value": os.path.abspath(args.main_sites)},
        {"Parameter": "All_strict_sites", "Value": os.path.abspath(args.all_strict_sites)},
        {"Parameter": "State_matrix", "Value": os.path.abspath(args.state_matrix)},
        {"Parameter": "Median_matrix", "Value": os.path.abspath(args.median_matrix)},
        {"Parameter": "Species_meta", "Value": os.path.abspath(args.species_meta)},
        {"Parameter": "Input_tree", "Value": os.path.abspath(args.tree)},
        {"Parameter": "Named_tree", "Value": os.path.abspath(named_tree)},
        {"Parameter": "Species_count", "Value": len(species)},
        {"Parameter": "Main_site_count", "Value": len(main_rows)},
        {"Parameter": "All_strict_site_count", "Value": len(strict_rows)},
        {"Parameter": "Nested_site_sets", "Value": "PASS"},
        {"Parameter": "Presence_encoding", "Value": "0=ABSENT;1=PRESENT;?=not_determinable"},
        {"Parameter": "Length3_encoding", "Value": "0=P34;1=P73;2=OTHER;?=absence_or_unresolved"},
        {"Parameter": "Peak34_window", "Value": "30-39 bp"},
        {"Parameter": "Peak73_window", "Value": "68-78 bp"},
        {"Parameter": "ASR_threshold", "Value": "0.70"},
        {"Parameter": "Tree_topology", "Value": "fixed with IQ-TREE -te"},
        {
            "Parameter": "Ascertainment_note",
            "Value": "peak-targeted sites; conditional ancestral states, not genome-wide absolute rates",
        },
    ]
    write_tsv(
        args.out_prefix + "_analysis_parameters.tsv",
        ["Parameter", "Value"],
        parameters,
    )

    run_qc = [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "Species_count", "Value": len(species)},
        {"Metric": "Tree_tip_count", "Value": len(tree_tips)},
        {"Metric": "Main_sites", "Value": len(main_rows)},
        {"Metric": "All_strict_sites", "Value": len(strict_rows)},
        {"Metric": "Main_nested_within_all_strict", "Value": "PASS"},
        {"Metric": "Tree_species_exact_match", "Value": "PASS"},
        {"Metric": "Tree_root_outgroup", "Value": args.outgroup},
        {"Metric": "Essential_focal_nodes_named", "Value": "PASS"},
        {"Metric": "Named_internal_nodes", "Value": len(named_nodes)},
        {"Metric": "Selection_uses_multi_outgroup_evidence", "Value": "NO"},
    ]
    write_tsv(
        args.out_prefix + "_run_qc.tsv",
        ["Metric", "Value"],
        run_qc,
    )

    print("=" * 72)
    print("50-SPECIES ASR INPUTS")
    print("=" * 72)
    print("Run status       : PASS")
    print(f"Species           : {len(species):,}")
    print(f"MAIN sites        : {len(main_rows):,}")
    print(f"ALL_STRICT sites  : {len(strict_rows):,}")
    print(f"Named tree        : {named_tree}")
    print(f"IQ-TREE script    : {iqtree_script}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise

