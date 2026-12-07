#!/usr/bin/env python3
"""Annotate robust enrichment terms and reduce GO redundancy with GO slim.

The input is the robust ENRICHED-term table produced by
test_species_stratified_function_enrichment.py.  This script:

  * adds official GO, KEGG KO and KEGG pathway names;
  * adds standard COG category descriptions (PFAM short names are retained);
  * maps enriched GO terms to their nearest goslim_generic ancestor(s);
  * assigns fractional weights when a GO term has several equally-near slim
    ancestors, avoiding arbitrary single-theme assignment;
  * selects an auditable representative GO term for every slim theme; and
  * ranks non-GO terms for later biological review and figure preparation.

The original enrichment rows are never overwritten.  Only the Python standard
library is required.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import Counter, defaultdict, deque
from pathlib import Path


GO_ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}
NAMESPACE_SHORT = {
    "biological_process": "BP",
    "molecular_function": "MF",
    "cellular_component": "CC",
}

COG_NAMES = {
    "A": "RNA processing and modification",
    "B": "Chromatin structure and dynamics",
    "C": "Energy production and conversion",
    "D": "Cell cycle control, cell division and chromosome partitioning",
    "E": "Amino acid transport and metabolism",
    "F": "Nucleotide transport and metabolism",
    "G": "Carbohydrate transport and metabolism",
    "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism",
    "J": "Translation, ribosomal structure and biogenesis",
    "K": "Transcription",
    "L": "Replication, recombination and repair",
    "M": "Cell wall, membrane and envelope biogenesis",
    "N": "Cell motility",
    "O": "Post-translational modification, protein turnover and chaperones",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolite biosynthesis, transport and catabolism",
    "R": "General function prediction only",
    "S": "Function unknown",
    "T": "Signal transduction mechanisms",
    "U": "Intracellular trafficking, secretion and vesicular transport",
    "V": "Defense mechanisms",
    "W": "Extracellular structures",
    "X": "Mobilome: prophages and transposons",
    "Y": "Nuclear structure",
    "Z": "Cytoskeleton",
}

DISEASE_LIKE_WORDS = re.compile(
    r"\b(cancer|infection|disease|addiction|cardiomyopathy|diabetes|virus|viral|"
    r"bacterial|parasitic|alzheimer|parkinson|huntington)\b", re.I
)


def parse_args():
    p = argparse.ArgumentParser(
        description="Annotate robust peak-function terms and reduce GO redundancy."
    )
    p.add_argument("--robust-enriched", required=True)
    p.add_argument("--go-obo", required=True, help="Official go-basic.obo")
    p.add_argument("--kegg-ko-list", required=True, help="Output of KEGG list/ko")
    p.add_argument(
        "--kegg-pathway-list", required=True,
        help="Output of KEGG list/pathway",
    )
    p.add_argument(
        "--output-prefix", default="All_species_peak_function_interpretation",
    )
    p.add_argument("--go-slim-subset", default="goslim_generic")
    p.add_argument(
        "--go-fallback-max-depth", type=int, default=3,
        help="For active GO terms lacking a generic-slim ancestor, use the nearest non-root ancestor at or below this depth.",
    )
    p.add_argument("--top-go-themes-per-ontology", type=int, default=10)
    p.add_argument("--top-non-go-per-database", type=int, default=30)
    return p.parse_args()


def fmt(x):
    if x is None or not math.isfinite(x):
        if x == math.inf:
            return "Inf"
        if x == -math.inf:
            return "-Inf"
        return "NA"
    return f"{x:.10g}"


def as_float(value):
    value = str(value).strip()
    if value == "Inf":
        return math.inf
    if value == "-Inf":
        return -math.inf
    if value in {"", "NA", "NaN", "nan"}:
        return math.nan
    return float(value)


def write_tsv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def parse_go_obo(path):
    terms = {}
    alt_to_id = {}
    data_version = "NA"
    current = None

    def finish(block):
        if not block or not block.get("id", "").startswith("GO:"):
            return
        go_id = block["id"]
        terms[go_id] = block
        for alt in block.get("alt_ids", []):
            alt_to_id[alt] = go_id

    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if current is None and line.startswith("data-version:"):
                data_version = line.split(":", 1)[1].strip()
            if line == "[Term]":
                finish(current)
                current = {
                    "id": "", "name": "", "namespace": "",
                    "parents": [], "alt_ids": [], "subsets": [],
                    "is_obsolete": False, "replaced_by": "",
                }
                continue
            if line.startswith("[") and line != "[Term]":
                finish(current)
                current = None
                continue
            if current is None or not line or line.startswith("!"):
                continue
            if line.startswith("id:"):
                current["id"] = line.split(":", 1)[1].strip()
            elif line.startswith("name:"):
                current["name"] = line.split(":", 1)[1].strip()
            elif line.startswith("namespace:"):
                current["namespace"] = line.split(":", 1)[1].strip()
            elif line.startswith("alt_id:"):
                current["alt_ids"].append(line.split(":", 1)[1].strip())
            elif line.startswith("subset:"):
                current["subsets"].append(line.split(":", 1)[1].strip())
            elif line.startswith("is_a:"):
                current["parents"].append(line.split(":", 1)[1].split()[0])
            elif line.startswith("relationship: part_of "):
                current["parents"].append(line.split()[2])
            elif line == "is_obsolete: true":
                current["is_obsolete"] = True
            elif line.startswith("replaced_by:"):
                current["replaced_by"] = line.split(":", 1)[1].strip()
        finish(current)

    for go_id, term in terms.items():
        term["parents"] = sorted(set(
            alt_to_id.get(parent, parent) for parent in term["parents"]
            if parent in terms or parent in alt_to_id
        ))
    return terms, alt_to_id, data_version


def resolve_go_id(go_id, terms, alt_to_id):
    canonical = alt_to_id.get(go_id, go_id)
    if canonical not in terms:
        return canonical, "UNMAPPED"
    term = terms[canonical]
    if term["is_obsolete"] and term["replaced_by"]:
        replacement = alt_to_id.get(term["replaced_by"], term["replaced_by"])
        if replacement in terms:
            return replacement, "OBSOLETE_REPLACED"
    if term["is_obsolete"]:
        return canonical, "OBSOLETE_NO_REPLACEMENT"
    return canonical, "ALT_ID" if canonical != go_id else "CURRENT"


def build_go_graph_helpers(terms):
    ancestor_cache = {}
    depth_cache = {}

    def ancestor_distances(go_id):
        if go_id in ancestor_cache:
            return ancestor_cache[go_id]
        distances = {go_id: 0}
        queue = deque([go_id])
        while queue:
            node = queue.popleft()
            distance = distances[node]
            for parent in terms.get(node, {}).get("parents", []):
                if parent not in distances or distance + 1 < distances[parent]:
                    distances[parent] = distance + 1
                    queue.append(parent)
        ancestor_cache[go_id] = distances
        return distances

    def depth(go_id, trail=None):
        if go_id in depth_cache:
            return depth_cache[go_id]
        if go_id in GO_ROOTS:
            depth_cache[go_id] = 0
            return 0
        trail = set() if trail is None else set(trail)
        if go_id in trail:
            return 0
        trail.add(go_id)
        parents = terms.get(go_id, {}).get("parents", [])
        value = 0 if not parents else 1 + max(depth(parent, trail) for parent in parents)
        depth_cache[go_id] = value
        return value

    return ancestor_distances, depth


def read_kegg_list(path, kind):
    mapping = {}
    malformed = 0
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t", 1)
            if len(parts) != 2:
                malformed += 1
                continue
            identifier, name = parts[0].strip(), parts[1].strip()
            identifier = identifier.split(":", 1)[-1]
            if kind == "PATHWAY":
                match = re.search(r"(?:map|ko)?(\d{5})$", identifier)
                if match:
                    identifier = "map" + match.group(1)
            elif kind == "KO":
                match = re.search(r"K\d{5}$", identifier)
                if match:
                    identifier = match.group(0)
            mapping[identifier] = name
    return mapping, malformed


def priority_score(row):
    q = max(1e-300, row["_q"])
    log2_or = row["_log2_or"]
    if not math.isfinite(log2_or):
        log2_or = 10.0 if log2_or > 0 else -10.0
    return (
        min(300.0, -math.log10(q))
        * min(10.0, abs(log2_or))
        * row["_direction_consistency"]
        * math.log10(row["_total_hits"] + 10.0)
    )


def annotate_row(row, go_terms, alt_to_id, go_depth, ko_names, pathway_names):
    db = row["Database"]
    term = row["Term"]
    out = dict(row)
    out.update({
        "Canonical_term": term, "Term_name": term, "Ontology": "NA",
        "GO_depth": "NA", "Term_mapping_status": "CURRENT",
        "Interpretation_warning": "NA",
    })
    if db == "GO":
        canonical, status = resolve_go_id(term, go_terms, alt_to_id)
        out["Canonical_term"] = canonical
        out["Term_mapping_status"] = status
        if canonical in go_terms:
            info = go_terms[canonical]
            out["Term_name"] = info["name"] or canonical
            out["Ontology"] = NAMESPACE_SHORT.get(info["namespace"], info["namespace"])
            out["GO_depth"] = go_depth(canonical)
    elif db == "KEGG_KO":
        key = term.split(":", 1)[-1]
        out["Canonical_term"] = key
        out["Term_name"] = ko_names.get(key, key)
        out["Term_mapping_status"] = "MAPPED" if key in ko_names else "UNMAPPED"
    elif db == "KEGG_PATHWAY":
        match = re.search(r"(\d{5})$", term)
        key = "map" + match.group(1) if match else term
        out["Canonical_term"] = key
        out["Term_name"] = pathway_names.get(key, key)
        out["Term_mapping_status"] = "MAPPED" if key in pathway_names else "UNMAPPED"
        if DISEASE_LIKE_WORDS.search(out["Term_name"]):
            out["Interpretation_warning"] = (
                "Conserved pathway module; do not infer the named disease or infection literally"
            )
    elif db == "COG":
        out["Term_name"] = COG_NAMES.get(term, term)
        out["Term_mapping_status"] = "MAPPED" if term in COG_NAMES else "UNMAPPED"
    elif db == "PFAM":
        out["Term_name"] = term
        out["Term_mapping_status"] = "PFAM_SHORT_NAME"
    return out


def median(values):
    values = sorted(values)
    n = len(values)
    if not n:
        return math.nan
    return values[n // 2] if n % 2 else (values[n // 2 - 1] + values[n // 2]) / 2


def main():
    args = parse_args()
    prefix = args.output_prefix
    print("[1/6] Reading GO ontology and KEGG name lists", flush=True)
    go_terms, alt_to_id, go_version = parse_go_obo(args.go_obo)
    ancestor_distances, go_depth = build_go_graph_helpers(go_terms)
    slim_ids = {
        go_id for go_id, info in go_terms.items()
        if args.go_slim_subset in info.get("subsets", []) and not info["is_obsolete"]
    }
    ko_names, malformed_ko = read_kegg_list(args.kegg_ko_list, "KO")
    pathway_names, malformed_path = read_kegg_list(args.kegg_pathway_list, "PATHWAY")

    print("[2/6] Annotating robust enriched terms", flush=True)
    rows = []
    with open(args.robust_enriched, "r", encoding="utf-8-sig", errors="replace", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        required = {
            "Peak_test", "Database", "Term", "BH_FDR", "MH_Log2_OR",
            "Direction_consistency_fraction", "Total_hits",
        }
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Robust-enriched table missing columns: {sorted(missing)}")
        original_fields = list(reader.fieldnames or [])
        for r in reader:
            r["_q"] = as_float(r["BH_FDR"])
            r["_log2_or"] = as_float(r["MH_Log2_OR"])
            r["_direction_consistency"] = as_float(r["Direction_consistency_fraction"])
            r["_total_hits"] = int(r["Total_hits"])
            annotated = annotate_row(
                r, go_terms, alt_to_id, go_depth, ko_names, pathway_names
            )
            annotated["Priority_score"] = priority_score(r)
            rows.append(annotated)

    rank_groups = defaultdict(list)
    for row in rows:
        rank_groups[(row["Peak_test"], row["Database"])].append(row)
    for group in rank_groups.values():
        group.sort(key=lambda r: (-r["Priority_score"], r["_q"], r["Canonical_term"]))
        for rank, row in enumerate(group, 1):
            row["Priority_rank_within_peak_database"] = rank

    annotation_fields = original_fields + [
        "Canonical_term", "Term_name", "Ontology", "GO_depth",
        "Term_mapping_status", "Interpretation_warning", "Priority_score",
        "Priority_rank_within_peak_database",
    ]
    clean_rows = []
    for row in sorted(rows, key=lambda r: (
        r["Peak_test"], r["Database"], r["Priority_rank_within_peak_database"]
    )):
        out = {k: v for k, v in row.items() if not k.startswith("_")}
        out["Priority_score"] = fmt(out["Priority_score"])
        clean_rows.append(out)
    write_tsv(prefix + "_annotated_robust_enriched_terms.tsv", annotation_fields, clean_rows)

    print("[3/6] Mapping GO terms to nearest generic GO-slim themes", flush=True)
    memberships = []
    go_without_generic_slim = 0
    go_using_depth_fallback = 0
    go_excluded_obsolete_or_unmapped = 0
    for row in rows:
        if row["Database"] != "GO" or row["Canonical_term"] not in go_terms:
            continue
        go_id = row["Canonical_term"]
        if row["Term_mapping_status"] in {"OBSOLETE_NO_REPLACEMENT", "UNMAPPED"}:
            go_excluded_obsolete_or_unmapped += 1
            memberships.append({
                "Peak_test": row["Peak_test"], "GO_ID": go_id,
                "GO_name": row["Term_name"], "Ontology": row["Ontology"],
                "GO_depth": row["GO_depth"], "GO_slim_ID": "EXCLUDED",
                "GO_slim_name": "Obsolete or unmapped GO term",
                "Theme_source": "EXCLUDED_OBSOLETE_OR_UNMAPPED",
                "Distance_to_slim": "NA", "Equally_near_slim_n": 0,
                "Membership_weight": 1.0, "BH_FDR": row["BH_FDR"],
                "MH_Log2_OR": row["MH_Log2_OR"],
                "Direction_consistency_fraction": row["Direction_consistency_fraction"],
                "Total_hits": row["Total_hits"], "Priority_score": row["Priority_score"],
            })
            continue
        distances = ancestor_distances(go_id)
        candidates = [(sid, distances[sid]) for sid in slim_ids if sid in distances]
        non_root = [x for x in candidates if x[0] not in GO_ROOTS]
        if non_root:
            candidates = non_root
        if candidates:
            min_distance = min(x[1] for x in candidates)
            nearest = sorted(sid for sid, distance in candidates if distance == min_distance)
            theme_source = "GOSLIM_GENERIC"
        else:
            go_without_generic_slim += 1
            fallback = [
                (ancestor, distance) for ancestor, distance in distances.items()
                if ancestor not in GO_ROOTS
                and ancestor in go_terms
                and not go_terms[ancestor]["is_obsolete"]
                and go_depth(ancestor) <= args.go_fallback_max_depth
            ]
            if fallback:
                deepest = max(go_depth(ancestor) for ancestor, _ in fallback)
                fallback = [x for x in fallback if go_depth(x[0]) == deepest]
                min_distance = min(distance for _, distance in fallback)
                nearest = sorted(
                    ancestor for ancestor, distance in fallback if distance == min_distance
                )
                theme_source = f"GO_DEPTH_{args.go_fallback_max_depth}_FALLBACK"
                go_using_depth_fallback += 1
            else:
                root_candidates = [root for root in GO_ROOTS if root in distances]
                nearest = sorted(root_candidates)
                min_distance = min((distances[x] for x in nearest), default=None)
                theme_source = "ONTOLOGY_ROOT_FALLBACK"
        if not nearest:
            go_excluded_obsolete_or_unmapped += 1
            memberships.append({
                "Peak_test": row["Peak_test"], "GO_ID": go_id,
                "GO_name": row["Term_name"], "Ontology": row["Ontology"],
                "GO_depth": row["GO_depth"], "GO_slim_ID": "EXCLUDED",
                "GO_slim_name": "No usable ontology ancestor",
                "Theme_source": "EXCLUDED_NO_USABLE_ANCESTOR",
                "Distance_to_slim": "NA",
                "Equally_near_slim_n": 0, "Membership_weight": 1.0,
                "BH_FDR": row["BH_FDR"], "MH_Log2_OR": row["MH_Log2_OR"],
                "Direction_consistency_fraction": row["Direction_consistency_fraction"],
                "Total_hits": row["Total_hits"], "Priority_score": row["Priority_score"],
            })
            continue
        weight = 1.0 / len(nearest)
        for slim_id in nearest:
            memberships.append({
                "Peak_test": row["Peak_test"], "GO_ID": go_id,
                "GO_name": row["Term_name"], "Ontology": row["Ontology"],
                "GO_depth": row["GO_depth"], "GO_slim_ID": slim_id,
                "GO_slim_name": go_terms[slim_id]["name"],
                "Theme_source": theme_source,
                "Distance_to_slim": min_distance,
                "Equally_near_slim_n": len(nearest), "Membership_weight": weight,
                "BH_FDR": row["BH_FDR"], "MH_Log2_OR": row["MH_Log2_OR"],
                "Direction_consistency_fraction": row["Direction_consistency_fraction"],
                "Total_hits": row["Total_hits"], "Priority_score": row["Priority_score"],
            })

    membership_fields = [
        "Peak_test", "GO_ID", "GO_name", "Ontology", "GO_depth", "GO_slim_ID",
        "GO_slim_name", "Theme_source", "Distance_to_slim", "Equally_near_slim_n",
        "Membership_weight", "BH_FDR", "MH_Log2_OR",
        "Direction_consistency_fraction", "Total_hits", "Priority_score",
    ]
    membership_clean = []
    for row in memberships:
        out = dict(row)
        for field in ("Membership_weight", "Priority_score"):
            if isinstance(out[field], float):
                out[field] = fmt(out[field])
        membership_clean.append(out)
    write_tsv(prefix + "_go_slim_term_membership.tsv", membership_fields, membership_clean)

    print("[4/6] Summarizing and ranking GO-slim themes", flush=True)
    theme_groups = defaultdict(list)
    for row in memberships:
        if row["Theme_source"].startswith("EXCLUDED"):
            continue
        theme_groups[(
            row["Peak_test"], row["Ontology"], row["GO_slim_ID"],
            row["GO_slim_name"], row["Theme_source"]
        )].append(row)
    themes = []
    for (peak, ontology, slim_id, slim_name, theme_source), members in theme_groups.items():
        unique_go = sorted(set(x["GO_ID"] for x in members))
        weighted_n = sum(x["Membership_weight"] for x in members)
        theme_score = sum(x["Membership_weight"] * x["Priority_score"] for x in members)
        representative = max(
            members,
            key=lambda x: (
                x["Priority_score"] * (1.0 + 0.05 * int(x["GO_depth"])),
                -as_float(x["BH_FDR"]), x["GO_ID"],
            ),
        )
        log2_values = [as_float(x["MH_Log2_OR"]) for x in members]
        finite_log2 = [x for x in log2_values if math.isfinite(x)]
        themes.append({
            "Peak_test": peak, "Ontology": ontology, "GO_slim_ID": slim_id,
            "GO_slim_name": slim_name, "Theme_source": theme_source,
            "Member_GO_term_n": len(unique_go),
            "Weighted_member_GO_term_n": weighted_n,
            "Representative_GO_ID": representative["GO_ID"],
            "Representative_GO_name": representative["GO_name"],
            "Representative_BH_FDR": representative["BH_FDR"],
            "Representative_MH_Log2_OR": representative["MH_Log2_OR"],
            "Best_BH_FDR": min(as_float(x["BH_FDR"]) for x in members),
            "Median_MH_Log2_OR": median(finite_log2),
            "Mean_direction_consistency": sum(
                as_float(x["Direction_consistency_fraction"]) * x["Membership_weight"]
                for x in members
            ) / weighted_n,
            "Theme_score": theme_score,
        })
    theme_rank_groups = defaultdict(list)
    for row in themes:
        theme_rank_groups[(row["Peak_test"], row["Ontology"])].append(row)
    for group in theme_rank_groups.values():
        group.sort(key=lambda r: (-r["Theme_score"], r["Best_BH_FDR"], r["GO_slim_ID"]))
        for rank, row in enumerate(group, 1):
            row["Theme_rank_within_peak_ontology"] = rank
            row["Top_theme_for_figure"] = (
                "YES" if rank <= args.top_go_themes_per_ontology else "NO"
            )
    theme_fields = [
        "Peak_test", "Ontology", "GO_slim_ID", "GO_slim_name", "Theme_source",
        "Member_GO_term_n", "Weighted_member_GO_term_n", "Representative_GO_ID",
        "Representative_GO_name", "Representative_BH_FDR",
        "Representative_MH_Log2_OR", "Best_BH_FDR", "Median_MH_Log2_OR",
        "Mean_direction_consistency", "Theme_score",
        "Theme_rank_within_peak_ontology", "Top_theme_for_figure",
    ]
    for row in themes:
        for field in (
            "Weighted_member_GO_term_n", "Best_BH_FDR", "Median_MH_Log2_OR",
            "Mean_direction_consistency", "Theme_score",
        ):
            row[field] = fmt(row[field])
    themes.sort(key=lambda r: (
        r["Peak_test"], r["Ontology"], r["Theme_rank_within_peak_ontology"]
    ))
    write_tsv(prefix + "_go_slim_theme_summary.tsv", theme_fields, themes)
    write_tsv(
        prefix + "_go_slim_top_themes.tsv", theme_fields,
        [r for r in themes if r["Top_theme_for_figure"] == "YES"],
    )

    print("[5/6] Ranking annotated non-GO terms", flush=True)
    non_go = [r for r in clean_rows if r["Database"] != "GO"]
    top_non_go = [
        r for r in non_go
        if int(r["Priority_rank_within_peak_database"]) <= args.top_non_go_per_database
    ]
    write_tsv(prefix + "_top_non_go_terms.tsv", annotation_fields, top_non_go)

    mapping_qc = []
    for db in sorted(set(r["Database"] for r in clean_rows)):
        group = [r for r in clean_rows if r["Database"] == db]
        mapped = sum(r["Term_mapping_status"] not in {"UNMAPPED", "OBSOLETE_NO_REPLACEMENT"}
                     for r in group)
        mapping_qc.append({
            "Database": db, "Robust_enriched_rows_n": len(group),
            "Mapped_rows_n": mapped, "Unmapped_rows_n": len(group) - mapped,
            "Mapped_fraction": mapped / len(group) if group else math.nan,
        })
    for row in mapping_qc:
        row["Mapped_fraction"] = fmt(row["Mapped_fraction"])
    write_tsv(prefix + "_term_mapping_qc.tsv", [
        "Database", "Robust_enriched_rows_n", "Mapped_rows_n", "Unmapped_rows_n",
        "Mapped_fraction",
    ], mapping_qc)

    parameters = [
        {"Parameter": "Robust_enriched_input", "Value": str(Path(args.robust_enriched).resolve())},
        {"Parameter": "GO_ontology", "Value": str(Path(args.go_obo).resolve())},
        {"Parameter": "GO_data_version", "Value": go_version},
        {"Parameter": "GO_slim_subset", "Value": args.go_slim_subset},
        {"Parameter": "GO_slim_assignment", "Value": "nearest non-root slim ancestor(s); tied assignments fractionally weighted"},
        {"Parameter": "GO_fallback_assignment", "Value": f"active terms without generic-slim ancestor -> nearest non-root ancestor with depth <= {args.go_fallback_max_depth}"},
        {"Parameter": "KEGG_KO_list", "Value": str(Path(args.kegg_ko_list).resolve())},
        {"Parameter": "KEGG_pathway_list", "Value": str(Path(args.kegg_pathway_list).resolve())},
        {"Parameter": "Top_GO_themes_per_peak_ontology", "Value": args.top_go_themes_per_ontology},
        {"Parameter": "Top_non_GO_per_peak_database", "Value": args.top_non_go_per_database},
        {"Parameter": "Priority_score", "Value": "-log10(FDR) x abs(log2OR) x direction_consistency x log10(total_hits+10)"},
    ]
    write_tsv(prefix + "_analysis_parameters.tsv", ["Parameter", "Value"], parameters)

    run_qc = [
        {"Metric": "Input_robust_enriched_rows_n", "Value": len(rows)},
        {"Metric": "GO_ontology_terms_n", "Value": len(go_terms)},
        {"Metric": "GO_slim_terms_n", "Value": len(slim_ids)},
        {"Metric": "KEGG_KO_names_n", "Value": len(ko_names)},
        {"Metric": "KEGG_pathway_names_n", "Value": len(pathway_names)},
        {"Metric": "Malformed_KEGG_KO_list_rows_n", "Value": malformed_ko},
        {"Metric": "Malformed_KEGG_pathway_list_rows_n", "Value": malformed_path},
        {"Metric": "GO_membership_rows_n", "Value": len(memberships)},
        {"Metric": "GO_terms_without_generic_slim_ancestor_n", "Value": go_without_generic_slim},
        {"Metric": "GO_terms_using_depth_fallback_n", "Value": go_using_depth_fallback},
        {"Metric": "GO_terms_excluded_obsolete_or_unmapped_n", "Value": go_excluded_obsolete_or_unmapped},
        {"Metric": "GO_slim_theme_rows_n", "Value": len(themes)},
        {"Metric": "Top_GO_theme_rows_n", "Value": sum(r["Top_theme_for_figure"] == "YES" for r in themes)},
        {"Metric": "Top_non_GO_rows_n", "Value": len(top_non_go)},
        {"Metric": "Unmapped_annotation_rows_n", "Value": sum(int(r["Unmapped_rows_n"]) for r in mapping_qc)},
    ]
    status = "PASS"
    if not rows or not go_terms or not slim_ids or malformed_ko or malformed_path:
        status = "REVIEW_REQUIRED"
    run_qc.append({"Metric": "Status", "Value": status})
    write_tsv(prefix + "_run_qc.tsv", ["Metric", "Value"], run_qc)
    print("[6/6] Done", flush=True)
    print(f"  Annotated robust enriched rows: {len(rows):,}", flush=True)
    print(f"  GO-slim themes: {len(themes):,}", flush=True)
    print(f"  Status: {status}", flush=True)


if __name__ == "__main__":
    main()
