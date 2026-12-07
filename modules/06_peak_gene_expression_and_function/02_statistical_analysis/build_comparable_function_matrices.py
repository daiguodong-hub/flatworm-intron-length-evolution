#!/usr/bin/env python3
"""Build database-specific, annotation-comparable peak-intron gene universes.

The script reads the peak-gene TARGET/LOCAL_CONTROL table and the validated
species-to-eggNOG manifest.  For each Peak_test x Species x functional
database, the enrichment universe is restricted to proteins that:

  1. occur in the selected eggNOG annotation output, and
  2. have at least one annotation term in that database.

This prevents unequal eggNOG query success or database coverage from being
misinterpreted as functional enrichment.  No enrichment P values are computed
here; the outputs are auditable inputs for species-stratified enrichment.

Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
from collections import Counter, defaultdict
from pathlib import Path


MISSING = {"", "-", ".", "NA", "N/A", "NaN", "nan", "None", "none", "null"}

DATABASE_SPECS = {
    "GO": "Column_GOs",
    "KEGG_KO": "Column_KEGG_ko",
    "KEGG_PATHWAY": "Column_KEGG_Pathway",
    "KEGG_MODULE": "Column_KEGG_Module",
    "KEGG_REACTION": "Column_KEGG_Reaction",
    "COG": "Column_COG_category",
    "PFAM": "Column_PFAMs",
}


def parse_args():
    p = argparse.ArgumentParser(
        description="Build annotation-comparable functional enrichment matrices."
    )
    p.add_argument(
        "--gene-sets", required=True,
        help="All_species_peak_function_gene_sets_foreground_background.tsv",
    )
    p.add_argument(
        "--annotation-manifest", required=True,
        help="Validated eggNOG species manifest with Selected_annotation_file.",
    )
    p.add_argument(
        "--output-prefix", default="All_species_peak_function_comparable",
    )
    p.add_argument(
        "--databases", default="GO,KEGG_KO,KEGG_PATHWAY,COG,PFAM",
        help="Comma-separated databases. Available: " + ",".join(DATABASE_SPECS),
    )
    p.add_argument(
        "--min-role-universe", type=int, default=20,
        help="Minimum annotated TARGET and LOCAL_CONTROL proteins for PASS.",
    )
    return p.parse_args()


def is_present(value):
    return value is not None and str(value).strip() not in MISSING


def fmt(value):
    if value is None or not math.isfinite(value):
        return "NA"
    return f"{value:.10g}"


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


def open_gzip_writer(path, fields):
    handle = gzip.open(path, "wt", encoding="utf-8", newline="")
    writer = csv.DictWriter(
        handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    return handle, writer


def load_gene_sets(path):
    rows, seen, conflicts = [], {}, []
    input_fields = []
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        input_fields = list(reader.fieldnames or [])
        required = {"Peak_test", "Species", "Group", "Protein_ID", "Set_role"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Gene-set table missing columns: {sorted(missing)}")
        for line_no, row in enumerate(reader, 2):
            peak = (row.get("Peak_test") or "").strip()
            species = (row.get("Species") or "").strip()
            group = (row.get("Group") or "").strip()
            protein = (row.get("Protein_ID") or "").strip()
            role = (row.get("Set_role") or "").strip()
            if not peak or not species or not group or not protein or role not in {
                "TARGET", "LOCAL_CONTROL"
            }:
                conflicts.append({
                    "Conflict_type": "INVALID_GENE_SET_ROW", "Line": line_no,
                    "Peak_test": peak, "Species": species,
                    "Protein_ID": protein, "Detail": role or "missing role",
                })
                continue
            key = (peak, species, protein)
            if key in seen:
                conflicts.append({
                    "Conflict_type": "DUPLICATE_PEAK_SPECIES_PROTEIN",
                    "Line": line_no, "Peak_test": peak, "Species": species,
                    "Protein_ID": protein,
                    "Detail": f"previous={seen[key]};current={role}",
                })
                continue
            seen[key] = role
            clean = dict(row)
            clean.update({
                "Peak_test": peak, "Species": species, "Group": group,
                "Protein_ID": protein, "Set_role": role,
            })
            rows.append(clean)
    return rows, input_fields, conflicts


def load_manifest(path, gene_species):
    manifest, conflicts = {}, []
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Species", "Group", "Selected_annotation_file"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Manifest missing columns: {sorted(missing)}")
        for line_no, row in enumerate(reader, 2):
            species = (row.get("Species") or "").strip()
            if not species:
                continue
            if species in manifest:
                conflicts.append({
                    "Conflict_type": "DUPLICATE_MANIFEST_SPECIES", "Line": line_no,
                    "Peak_test": "NA", "Species": species,
                    "Protein_ID": "NA", "Detail": "duplicate manifest row",
                })
                continue
            manifest[species] = row
    missing_species = sorted(set(gene_species).difference(manifest))
    if missing_species:
        raise RuntimeError("Species missing from manifest: " + ",".join(missing_species))
    return manifest, conflicts


def find_eggnog_header(path):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("##"):
                continue
            if line.startswith("#"):
                fields = line.lstrip("#").rstrip("\r\n").split("\t")
                if fields and fields[0] in {"query", "query_name", "query_id", "Protein_ID"}:
                    return fields
                continue
            break
    return None


def resolve_database_columns(manifest_rows, header, databases):
    header_set = set(header)
    resolved = {}
    for database in databases:
        manifest_column = DATABASE_SPECS[database]
        candidates = sorted({
            (row.get(manifest_column) or "").strip()
            for row in manifest_rows if is_present(row.get(manifest_column))
        })
        resolved[database] = next((x for x in candidates if x in header_set), None)
    return resolved


def parse_terms(database, value):
    if not is_present(value):
        return ()
    raw = str(value).strip()
    if database == "GO":
        terms = re.findall(r"GO:\d+", raw)
    elif database == "KEGG_KO":
        terms = re.findall(r"K\d{5}", raw)
    elif database == "KEGG_MODULE":
        terms = re.findall(r"M\d{5}", raw)
    elif database == "KEGG_REACTION":
        terms = re.findall(r"R\d{5}", raw)
    elif database == "PFAM":
        terms = re.findall(r"PF\d+", raw, flags=re.IGNORECASE)
        terms = [x.upper() for x in terms]
    elif database == "COG":
        terms = re.findall(r"[A-Z]", raw.upper())
    elif database == "KEGG_PATHWAY":
        terms = re.findall(r"[A-Za-z]+\d{5}", raw)
    else:
        terms = re.split(r"[,;|]", raw)
    if not terms:
        terms = [x.strip() for x in re.split(r"[,;|]", raw) if x.strip()]
    return tuple(sorted(set(terms)))


def read_annotation_file(path, manifest_rows, wanted_ids, databases):
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(path)
    header = find_eggnog_header(path)
    if not header:
        raise RuntimeError(f"Cannot detect eggNOG header in {path}")
    resolved = resolve_database_columns(manifest_rows, header, databases)
    missing_columns = [db for db, column in resolved.items() if column is None]
    if missing_columns:
        raise RuntimeError(
            f"Unresolved eggNOG columns in {path}: {','.join(missing_columns)}"
        )
    indices = {db: header.index(column) for db, column in resolved.items()}
    max_index = max([0] + list(indices.values()))
    annotations, malformed, duplicate, conflicting = {}, 0, 0, 0
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) <= max_index:
                malformed += 1
                continue
            protein = fields[0].strip()
            if protein not in wanted_ids:
                continue
            rec = {
                database: parse_terms(database, fields[index])
                for database, index in indices.items()
            }
            if protein in annotations:
                duplicate += 1
                if rec != annotations[protein]:
                    conflicting += 1
                continue
            annotations[protein] = rec
    return annotations, resolved, malformed, duplicate, conflicting


def main():
    args = parse_args()
    if args.min_role_universe < 1:
        raise ValueError("--min-role-universe must be at least 1")
    databases = []
    for token in args.databases.split(","):
        database = token.strip().upper()
        if not database:
            continue
        if database not in DATABASE_SPECS:
            raise ValueError(f"Unknown database: {database}")
        if database not in databases:
            databases.append(database)
    if not databases:
        raise ValueError("No databases selected")

    gene_path = Path(args.gene_sets).expanduser().resolve()
    manifest_path = Path(args.annotation_manifest).expanduser().resolve()
    prefix = Path(args.output_prefix).expanduser()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if not gene_path.is_file():
        raise FileNotFoundError(gene_path)
    if not manifest_path.is_file():
        raise FileNotFoundError(manifest_path)

    print("[1/5] Loading peak-gene sets and eggNOG manifest", flush=True)
    gene_rows, input_fields, conflicts = load_gene_sets(gene_path)
    gene_species = sorted({row["Species"] for row in gene_rows})
    manifest, manifest_conflicts = load_manifest(manifest_path, gene_species)
    conflicts.extend(manifest_conflicts)
    group_conflicts = sorted({
        row["Species"] for row in gene_rows
        if (manifest[row["Species"]].get("Group") or "").strip() != row["Group"]
    })
    if group_conflicts:
        raise RuntimeError("Species Group conflicts: " + ",".join(group_conflicts))

    ids_by_species = defaultdict(set)
    for row in gene_rows:
        ids_by_species[row["Species"]].add(row["Protein_ID"])
    file_to_species = defaultdict(list)
    for species in gene_species:
        annotation_file = (
            manifest[species].get("Selected_annotation_file") or ""
        ).strip()
        if not is_present(annotation_file):
            raise RuntimeError(f"No selected annotation file for {species}")
        file_to_species[annotation_file].append(species)

    print(f"[2/5] Reading {len(file_to_species)} selected eggNOG files", flush=True)
    annotation_by_protein = {}
    file_audit_rows = []
    total_malformed = total_duplicate = total_conflicting = 0
    for annotation_file, species_list in sorted(file_to_species.items()):
        wanted = set().union(*(ids_by_species[x] for x in species_list))
        selected_manifest = [manifest[x] for x in species_list]
        print(
            f"  {Path(annotation_file).name}: {len(species_list)} species, "
            f"{len(wanted):,} required IDs", flush=True,
        )
        annotations, resolved, malformed, duplicate, conflicting = (
            read_annotation_file(
                annotation_file, selected_manifest, wanted, databases
            )
        )
        overlap = sum(x in annotation_by_protein for x in annotations)
        for protein, rec in annotations.items():
            if protein not in annotation_by_protein:
                annotation_by_protein[protein] = rec
        total_malformed += malformed
        total_duplicate += duplicate
        total_conflicting += conflicting
        file_audit_rows.append({
            "Annotation_file": str(Path(annotation_file).expanduser().resolve()),
            "Species_n": len(species_list), "Species": ";".join(species_list),
            "Required_unique_Protein_ID_n": len(wanted),
            "Matched_unique_Protein_ID_n": len(annotations),
            "Matched_fraction": fmt(len(annotations) / len(wanted) if wanted else None),
            "Malformed_data_rows": malformed,
            "Duplicate_selected_query_rows": duplicate,
            "Conflicting_duplicate_query_rows": conflicting,
            "Protein_IDs_already_seen_in_other_selected_file_n": overlap,
            **{f"Resolved_column_{db}": resolved[db] for db in databases},
        })

    print("[3/5] Writing protein-by-database status and term incidence", flush=True)
    status_fields = list(input_fields) + [
        "Database", "Query_present", "Database_annotated", "Term_n",
        "Terms", "Included_in_database_universe", "Exclusion_reason",
    ]
    incidence_fields = [
        "Peak_test", "Species", "Group", "Database", "Term",
        "Protein_ID", "Set_role",
    ]
    status_handle, status_writer = open_gzip_writer(
        Path(str(prefix) + "_protein_database_status.tsv.gz"), status_fields
    )
    incidence_handle, incidence_writer = open_gzip_writer(
        Path(str(prefix) + "_term_incidence.tsv.gz"), incidence_fields
    )

    # counts[(test,species,group,database,role)] and term counts at species level
    counts = defaultdict(Counter)
    term_counts = defaultdict(Counter)
    run = Counter()
    try:
        for row in gene_rows:
            annotation = annotation_by_protein.get(row["Protein_ID"])
            query_present = annotation is not None
            for database in databases:
                terms = annotation.get(database, ()) if annotation else ()
                included = bool(terms)
                if not query_present:
                    exclusion = "QUERY_NOT_PRESENT"
                elif not included:
                    exclusion = "NO_DATABASE_TERM"
                else:
                    exclusion = "NA"
                output = dict(row)
                output.update({
                    "Database": database,
                    "Query_present": int(query_present),
                    "Database_annotated": int(bool(terms)),
                    "Term_n": len(terms), "Terms": ";".join(terms),
                    "Included_in_database_universe": int(included),
                    "Exclusion_reason": exclusion,
                })
                status_writer.writerow(output)
                key = (
                    row["Peak_test"], row["Species"], row["Group"],
                    database, row["Set_role"],
                )
                counts[key]["ORIGINAL"] += 1
                counts[key]["QUERY_PRESENT"] += int(query_present)
                counts[key]["UNIVERSE"] += int(included)
                counts[key]["TERM_ASSIGNMENTS"] += len(terms)
                if included:
                    run["Protein_database_universe_rows"] += 1
                    for term in terms:
                        incidence_writer.writerow({
                            "Peak_test": row["Peak_test"],
                            "Species": row["Species"], "Group": row["Group"],
                            "Database": database, "Term": term,
                            "Protein_ID": row["Protein_ID"],
                            "Set_role": row["Set_role"],
                        })
                        term_key = (
                            row["Peak_test"], row["Species"], row["Group"],
                            database, term,
                        )
                        term_counts[term_key][row["Set_role"]] += 1
                        run["Term_incidence_rows"] += 1
                run["Protein_database_status_rows"] += 1
    finally:
        status_handle.close()
        incidence_handle.close()

    print("[4/5] Summarizing comparable universes and term counts", flush=True)
    universe_rows, decision_rows = [], []
    units = sorted({key[:4] for key in counts})
    for peak, species, group, database in units:
        target = counts[(peak, species, group, database, "TARGET")]
        control = counts[(peak, species, group, database, "LOCAL_CONTROL")]
        reasons = []
        if target["UNIVERSE"] < args.min_role_universe:
            reasons.append("TARGET universe below minimum")
        if control["UNIVERSE"] < args.min_role_universe:
            reasons.append("LOCAL_CONTROL universe below minimum")
        status = "PASS" if not reasons else "REVIEW_REQUIRED"
        universe_rows.append({
            "Peak_test": peak, "Species": species, "Group": group,
            "Database": database,
            "Target_original_n": target["ORIGINAL"],
            "Target_query_present_n": target["QUERY_PRESENT"],
            "Target_universe_n": target["UNIVERSE"],
            "Target_term_assignment_n": target["TERM_ASSIGNMENTS"],
            "Control_original_n": control["ORIGINAL"],
            "Control_query_present_n": control["QUERY_PRESENT"],
            "Control_universe_n": control["UNIVERSE"],
            "Control_term_assignment_n": control["TERM_ASSIGNMENTS"],
            "Target_universe_fraction_original": fmt(
                target["UNIVERSE"] / target["ORIGINAL"] if target["ORIGINAL"] else None
            ),
            "Control_universe_fraction_original": fmt(
                control["UNIVERSE"] / control["ORIGINAL"] if control["ORIGINAL"] else None
            ),
        })
        decision_rows.append({
            "Peak_test": peak, "Species": species, "Group": group,
            "Database": database,
            "Target_universe_n": target["UNIVERSE"],
            "Control_universe_n": control["UNIVERSE"],
            "Universe_QC_status": status,
            "Universe_QC_reason": "; ".join(reasons) if reasons else "NA",
        })

    term_rows = []
    universe_lookup = {
        (r["Peak_test"], r["Species"], r["Group"], r["Database"]): r
        for r in universe_rows
    }
    for (peak, species, group, database, term), values in sorted(term_counts.items()):
        u = universe_lookup[(peak, species, group, database)]
        term_rows.append({
            "Peak_test": peak, "Species": species, "Group": group,
            "Database": database, "Term": term,
            "Target_universe_n": u["Target_universe_n"],
            "Target_term_n": values["TARGET"],
            "Control_universe_n": u["Control_universe_n"],
            "Control_term_n": values["LOCAL_CONTROL"],
        })

    write_tsv(
        Path(str(prefix) + "_universe_by_species_database.tsv"),
        [
            "Peak_test", "Species", "Group", "Database",
            "Target_original_n", "Target_query_present_n", "Target_universe_n",
            "Target_term_assignment_n", "Control_original_n",
            "Control_query_present_n", "Control_universe_n",
            "Control_term_assignment_n", "Target_universe_fraction_original",
            "Control_universe_fraction_original",
        ], universe_rows,
    )
    write_tsv(
        Path(str(prefix) + "_universe_decisions.tsv"),
        [
            "Peak_test", "Species", "Group", "Database",
            "Target_universe_n", "Control_universe_n",
            "Universe_QC_status", "Universe_QC_reason",
        ], decision_rows,
    )
    write_tsv(
        Path(str(prefix) + "_term_counts_by_species.tsv"),
        [
            "Peak_test", "Species", "Group", "Database", "Term",
            "Target_universe_n", "Target_term_n",
            "Control_universe_n", "Control_term_n",
        ], term_rows,
    )
    write_tsv(
        Path(str(prefix) + "_file_audit.tsv"),
        [
            "Annotation_file", "Species_n", "Species",
            "Required_unique_Protein_ID_n", "Matched_unique_Protein_ID_n",
            "Matched_fraction", "Malformed_data_rows",
            "Duplicate_selected_query_rows", "Conflicting_duplicate_query_rows",
            "Protein_IDs_already_seen_in_other_selected_file_n",
            *[f"Resolved_column_{db}" for db in databases],
        ], file_audit_rows,
    )
    write_tsv(
        Path(str(prefix) + "_conflicts.tsv"),
        [
            "Conflict_type", "Line", "Peak_test", "Species",
            "Protein_ID", "Detail",
        ], conflicts,
    )

    print("[5/5] Writing run QC", flush=True)
    decision_counts = Counter(row["Universe_QC_status"] for row in decision_rows)
    overall_status = "PASS"
    if conflicts or total_malformed or total_conflicting:
        overall_status = "REVIEW_REQUIRED"
    if decision_counts["REVIEW_REQUIRED"]:
        overall_status = "REVIEW_REQUIRED"
    parameter_rows = [
        {"Parameter": "Gene_set_table", "Value": str(gene_path)},
        {"Parameter": "Annotation_manifest", "Value": str(manifest_path)},
        {"Parameter": "Join_key", "Value": "exact Protein_ID"},
        {"Parameter": "Databases", "Value": ",".join(databases)},
        {"Parameter": "Universe_definition", "Value": "eggNOG query present AND at least one term in the tested database"},
        {"Parameter": "Universe_scope", "Value": "Peak_test x Species x Database x Set_role"},
        {"Parameter": "Min_role_universe", "Value": args.min_role_universe},
        {"Parameter": "Enrichment_statistics", "Value": "not performed in this step"},
    ]
    write_tsv(
        Path(str(prefix) + "_analysis_parameters.tsv"),
        ["Parameter", "Value"], parameter_rows,
    )
    run_rows = [
        {"Metric": "Input_gene_set_rows_retained", "Value": len(gene_rows)},
        {"Metric": "Species_n", "Value": len(gene_species)},
        {"Metric": "Peak_tests_n", "Value": len({x["Peak_test"] for x in gene_rows})},
        {"Metric": "Databases_n", "Value": len(databases)},
        {"Metric": "Selected_annotation_files_n", "Value": len(file_to_species)},
        {"Metric": "Matched_unique_Protein_ID_n", "Value": len(annotation_by_protein)},
        {"Metric": "Protein_database_status_rows", "Value": run["Protein_database_status_rows"]},
        {"Metric": "Protein_database_universe_rows", "Value": run["Protein_database_universe_rows"]},
        {"Metric": "Term_incidence_rows", "Value": run["Term_incidence_rows"]},
        {"Metric": "Unique_species_database_terms_n", "Value": len(term_rows)},
        {"Metric": "Universe_comparison_units_n", "Value": len(decision_rows)},
        {"Metric": "Universe_QC_PASS_n", "Value": decision_counts["PASS"]},
        {"Metric": "Universe_QC_REVIEW_REQUIRED_n", "Value": decision_counts["REVIEW_REQUIRED"]},
        {"Metric": "Malformed_selected_annotation_rows", "Value": total_malformed},
        {"Metric": "Duplicate_selected_query_rows", "Value": total_duplicate},
        {"Metric": "Conflicting_duplicate_selected_query_rows", "Value": total_conflicting},
        {"Metric": "Conflicts_n", "Value": len(conflicts)},
        {"Metric": "Status", "Value": overall_status},
    ]
    write_tsv(
        Path(str(prefix) + "_run_qc.tsv"), ["Metric", "Value"], run_rows
    )
    print(f"Done. Overall status: {overall_status}", flush=True)
    print(f"  PASS universes: {decision_counts['PASS']}", flush=True)
    print(
        f"  REVIEW_REQUIRED universes: {decision_counts['REVIEW_REQUIRED']}",
        flush=True,
    )
    print(f"Output prefix: {prefix}", flush=True)


if __name__ == "__main__":
    main()
