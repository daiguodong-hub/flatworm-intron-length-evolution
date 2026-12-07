#!/usr/bin/env python3
"""Prepare auditable 50-species gene sets for peak-window function analyses.

This stage deliberately does not use adjacent intron lengths as a biological
control.  It creates whole, intron-containing gene universes for three
within-lineage tests and a direct Cestoda 73-only versus 34-only comparison.
Protein length and OrthoFinder orthogroup are attached for downstream matched
analyses and orthogroup-block robustness tests.

Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path


TESTS = {
    "TREM_W34": ("Trematoda", "HAS_W34", "NO_W34"),
    "CEST_W34": ("Cestoda", "HAS_W34", "NO_W34"),
    "CEST_W73": ("Cestoda", "HAS_W73", "NO_W73"),
    "CEST_W73_ONLY_VS_W34_ONLY": ("Cestoda", "W73_ONLY", "W34_ONLY"),
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--introns", required=True,
                   help="All_50_species_intron_AA_position.tsv or intron-detail TSV")
    p.add_argument("--species-metadata", required=True,
                   help="species_group_50.tsv")
    p.add_argument("--proteome-dir", required=True,
                   help="Directory containing the 50 OrthoFinder input FASTAs")
    p.add_argument("--orthogroups", required=True,
                   help="OrthoFinder Orthogroups.tsv")
    p.add_argument("--output-prefix", required=True)
    p.add_argument("--expected-species", type=int, default=50)
    p.add_argument("--expected-cestoda", type=int, default=19)
    p.add_argument("--expected-trematoda", type=int, default=11)
    p.add_argument("--min-protein-length-mapping", type=float, default=0.95)
    p.add_argument("--min-orthogroup-mapping", type=float, default=0.70)
    return p.parse_args()


def open_text(path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace")
    return path.open("r", encoding="utf-8-sig", errors="replace")


def write_tsv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def integer(value):
    try:
        x = float(str(value).strip())
        return int(x) if math.isfinite(x) and x.is_integer() else None
    except (TypeError, ValueError):
        return None


def read_metadata(path):
    rows = {}
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Species", "Group"}
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"Species metadata missing columns: {sorted(missing)}")
        for line, row in enumerate(reader, 2):
            species, group = row["Species"].strip(), row["Group"].strip()
            if not species or not group:
                raise ValueError(f"Blank metadata field at line {line}")
            if species in rows:
                raise ValueError(f"Duplicate metadata species: {species}")
            rows[species] = group
    return rows


def fasta_records(path):
    current = None
    length = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if current is not None:
                    yield current, length
                current = line[1:].strip().split()[0]
                length = 0
            elif current is not None:
                length += sum(c.isalpha() or c == "*" for c in line.strip())
    if current is not None:
        yield current, length


def species_from_label(label, metadata):
    value = label
    for suffix in (".gz", ".fasta", ".faa", ".fa"):
        if value.lower().endswith(suffix):
            value = value[:-len(suffix)]
    for suffix in ("_protein1", "_protein"):
        if value.endswith(suffix):
            value = value[:-len(suffix)]
    return value if value in metadata else None


def load_protein_lengths(directory, metadata):
    directory = Path(directory)
    files = sorted(
        p for p in directory.iterdir()
        if p.is_file() and any(str(p).lower().endswith(x) for x in
                               (".fa", ".faa", ".fasta", ".fa.gz", ".faa.gz", ".fasta.gz"))
    )
    if not files:
        raise ValueError(f"No protein FASTA files found in {directory}")
    lengths = {}
    conflicts = []
    for path in files:
        species = species_from_label(path.name, metadata)
        if species is None:
            conflicts.append(("NA", path.name, "NA", "UNRESOLVED_FASTA_SPECIES"))
            continue
        for protein, length in fasta_records(path):
            key = (species, protein)
            if key in lengths and lengths[key] != length:
                conflicts.append((species, protein, lengths[key], f"new={length};source={path}"))
                lengths[key] = None
            elif key not in lengths:
                lengths[key] = length
    return lengths, files, conflicts


def split_members(value):
    return [x.strip() for x in value.replace(",", " ").split() if x.strip()]


def load_orthogroups(path, metadata):
    protein_to_og = {}
    conflicts = []
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or reader.fieldnames[0] != "Orthogroup":
            raise ValueError("Orthogroups.tsv must begin with Orthogroup")
        species_columns = reader.fieldnames[1:]
        column_species = {column: species_from_label(column, metadata) for column in species_columns}
        for row in reader:
            og = row["Orthogroup"].strip()
            for column in species_columns:
                species = column_species[column]
                if species is None:
                    conflicts.append(("NA", column, "NA", "UNRESOLVED_ORTHOGROUP_SPECIES"))
                    continue
                for protein in split_members(row.get(column, "")):
                    key = (species, protein)
                    previous = protein_to_og.get(key)
                    if previous is not None and previous != og:
                        conflicts.append((species, protein, previous, f"new={og};column={column}"))
                        protein_to_og[key] = None
                    elif key not in protein_to_og:
                        protein_to_og[key] = og
    return protein_to_og, species_columns, conflicts


def peak_category(p34, p73):
    if p34 and p73:
        return "W34_AND_W73"
    if p34:
        return "W34_ONLY"
    if p73:
        return "W73_ONLY"
    return "NEITHER_WINDOW"


def role_for(test, has34, has73, category):
    if test.endswith("W73_ONLY_VS_W34_ONLY"):
        if category == "W73_ONLY":
            return "TARGET"
        if category == "W34_ONLY":
            return "COMPARATOR"
        return None
    if test.endswith("W34"):
        return "TARGET" if has34 else "BACKGROUND"
    if test.endswith("W73"):
        return "TARGET" if has73 else "BACKGROUND"
    raise AssertionError(test)


def main():
    a = parse_args()
    prefix = Path(a.output_prefix).expanduser().resolve()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    metadata = read_metadata(a.species_metadata)
    protein_lengths, fasta_files, length_conflicts = load_protein_lengths(a.proteome_dir, metadata)
    protein_to_og, og_columns, og_conflicts = load_orthogroups(a.orthogroups, metadata)

    print("[1/5] Collapsing 50-species introns to protein/gene units", flush=True)
    genes = defaultdict(Counter)
    transcripts = defaultdict(set)
    seen_introns = set()
    observed_groups = {}
    stats = Counter()
    input_species = set()
    with open_text(a.introns) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Species", "Group", "Protein_ID", "Transcript_ID",
                    "Intron_length", "Total_introns", "Chr", "Intron_start", "Intron_end"}
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"Intron table missing columns: {sorted(missing)}")
        for line, row in enumerate(reader, 2):
            stats["Input_intron_rows"] += 1
            species = row["Species"].strip()
            group = row["Group"].strip()
            protein = row["Protein_ID"].strip()
            transcript = row["Transcript_ID"].strip()
            length = integer(row["Intron_length"])
            start, end = integer(row["Intron_start"]), integer(row["Intron_end"])
            if not species or not protein or length is None or start is None or end is None:
                stats["Invalid_rows"] += 1
                continue
            if species not in metadata:
                stats["Species_absent_from_metadata_rows"] += 1
                continue
            if metadata[species] in {"Cestoda", "Trematoda"} and group != metadata[species]:
                raise ValueError(f"Focal group mismatch for {species}: intron={group}, metadata={metadata[species]}")
            intron_key = (species, protein, row["Chr"].strip(), start, end)
            if intron_key in seen_introns:
                stats["Duplicate_intron_rows"] += 1
                continue
            seen_introns.add(intron_key)
            input_species.add(species)
            observed_groups[species] = metadata[species]
            key = (species, protein)
            g = genes[key]
            g["Observed_introns"] += 1
            declared = integer(row["Total_introns"])
            if declared is not None:
                g["Declared_total_introns_max"] = max(g["Declared_total_introns_max"], declared)
            if 30 <= length <= 39:
                g["W34_introns"] += 1
            if 68 <= length <= 78:
                g["W73_introns"] += 1
            if transcript:
                transcripts[key].add(transcript)

    print("[2/5] Attaching protein length and Orthogroup", flush=True)
    manifest = []
    memberships = []
    count_acc = defaultdict(Counter)
    og_acc = defaultdict(Counter)
    for (species, protein), g in sorted(genes.items()):
        group = metadata[species]
        has34, has73 = g["W34_introns"] > 0, g["W73_introns"] > 0
        category = peak_category(has34, has73)
        protein_length = protein_lengths.get((species, protein))
        og = protein_to_og.get((species, protein))
        row = {
            "Species": species, "Group": group, "Protein_ID": protein,
            "Transcript_IDs": ";".join(sorted(transcripts[(species, protein)])),
            "Protein_length_aa": protein_length if protein_length is not None else "NA",
            "Observed_introns": g["Observed_introns"],
            "Declared_total_introns_max": g["Declared_total_introns_max"] or "NA",
            "W34_30_39_introns": g["W34_introns"],
            "W73_68_78_introns": g["W73_introns"],
            "Peak_gene_category": category,
            "Orthogroup": og if og else "UNASSIGNED",
            "Protein_length_mapped": "YES" if protein_length is not None else "NO",
            "Orthogroup_mapped": "YES" if og else "NO",
        }
        manifest.append(row)
        if og:
            og_acc[(group, og)][category] += 1
        for test, (test_group, _, _) in TESTS.items():
            if group != test_group:
                continue
            role = role_for(test, has34, has73, category)
            if role is None:
                count_acc[(test, species)]["EXCLUDED_FROM_DIRECT_CONTRAST"] += 1
                continue
            memberships.append({
                "Test": test, "Species": species, "Group": group,
                "Protein_ID": protein, "Role": role,
                "Peak_gene_category": category,
                "Observed_introns": g["Observed_introns"],
                "Protein_length_aa": protein_length if protein_length is not None else "NA",
                "Orthogroup": og if og else "UNASSIGNED",
            })
            count_acc[(test, species)][role] += 1

    print("[3/5] Summarizing species and orthogroup coverage", flush=True)
    species_rows = []
    for (test, species), counts in sorted(count_acc.items()):
        total = sum(counts.values())
        species_rows.append({
            "Test": test, "Species": species, "Group": metadata[species],
            "Target_genes": counts["TARGET"],
            "Background_genes": counts["BACKGROUND"],
            "Comparator_genes": counts["COMPARATOR"],
            "Excluded_from_direct_contrast": counts["EXCLUDED_FROM_DIRECT_CONTRAST"],
            "Eligible_genes": total,
        })
    og_rows = []
    for (group, og), counts in sorted(og_acc.items()):
        og_rows.append({
            "Group": group, "Orthogroup": og,
            "Genes": sum(counts.values()),
            "W34_ONLY": counts["W34_ONLY"], "W73_ONLY": counts["W73_ONLY"],
            "W34_AND_W73": counts["W34_AND_W73"],
            "NEITHER_WINDOW": counts["NEITHER_WINDOW"],
        })

    print("[4/5] Writing analysis inputs", flush=True)
    write_tsv(str(prefix) + "_gene_manifest.tsv", [
        "Species", "Group", "Protein_ID", "Transcript_IDs", "Protein_length_aa",
        "Observed_introns", "Declared_total_introns_max", "W34_30_39_introns",
        "W73_68_78_introns", "Peak_gene_category", "Orthogroup",
        "Protein_length_mapped", "Orthogroup_mapped",
    ], manifest)
    write_tsv(str(prefix) + "_test_membership.tsv", [
        "Test", "Species", "Group", "Protein_ID", "Role", "Peak_gene_category",
        "Observed_introns", "Protein_length_aa", "Orthogroup",
    ], memberships)
    write_tsv(str(prefix) + "_species_test_counts.tsv", [
        "Test", "Species", "Group", "Target_genes", "Background_genes",
        "Comparator_genes", "Excluded_from_direct_contrast", "Eligible_genes",
    ], species_rows)
    write_tsv(str(prefix) + "_orthogroup_category_counts.tsv", [
        "Group", "Orthogroup", "Genes", "W34_ONLY", "W73_ONLY",
        "W34_AND_W73", "NEITHER_WINDOW",
    ], og_rows)

    print("[5/5] Final QC", flush=True)
    focal = [r for r in manifest if r["Group"] in {"Cestoda", "Trematoda"}]
    length_mapped = sum(r["Protein_length_mapped"] == "YES" for r in focal)
    og_mapped = sum(r["Orthogroup_mapped"] == "YES" for r in focal)
    length_fraction = length_mapped / len(focal) if focal else 0
    og_fraction = og_mapped / len(focal) if focal else 0
    cestoda_n = sum(g == "Cestoda" for g in metadata.values())
    trematoda_n = sum(g == "Trematoda" for g in metadata.values())
    failures = []
    if len(metadata) != a.expected_species:
        failures.append("METADATA_SPECIES_COUNT")
    if input_species != set(metadata):
        failures.append("INTRON_SPECIES_SET")
    if cestoda_n != a.expected_cestoda or trematoda_n != a.expected_trematoda:
        failures.append("FOCAL_GROUP_COUNTS")
    if length_fraction < a.min_protein_length_mapping:
        failures.append("PROTEIN_LENGTH_MAPPING")
    if og_fraction < a.min_orthogroup_mapping:
        failures.append("ORTHOGROUP_MAPPING")
    if length_conflicts or og_conflicts:
        failures.append("IDENTIFIER_CONFLICTS")
    status = "PASS" if not failures else "REVIEW_REQUIRED"

    conflict_rows = []
    for species, protein, old, source in length_conflicts:
        conflict_rows.append({"Item": f"{species}|{protein}", "Reason": "PROTEIN_FASTA_MAPPING_CONFLICT",
                              "Detail": f"old={old};{source}"})
    for species, protein, old, source in og_conflicts:
        conflict_rows.append({"Item": f"{species}|{protein}", "Reason": "ORTHOGROUP_MAPPING_CONFLICT",
                              "Detail": f"old={old};{source}"})
    write_tsv(str(prefix) + "_conflicts.tsv", ["Item", "Reason", "Detail"], conflict_rows)
    params = [
        {"Parameter": "W34_window", "Value": "30-39 bp"},
        {"Parameter": "W73_window", "Value": "68-78 bp"},
        {"Parameter": "Primary_analysis_unit", "Value": "species-specific protein/gene"},
        {"Parameter": "Within_lineage_background", "Value": "all other intron-containing genes in that lineage"},
        {"Parameter": "Direct_Cestoda_contrast", "Value": "W73_ONLY versus W34_ONLY"},
        {"Parameter": "Adjacent_length_control_policy", "Value": "not used as causal control"},
        {"Parameter": "Downstream_adjustment", "Value": "species;log1p(intron_count);log1p(protein_length)"},
        {"Parameter": "Downstream_robustness", "Value": "orthogroup block bootstrap;leave-one-species-out"},
    ]
    write_tsv(str(prefix) + "_analysis_parameters.tsv", ["Parameter", "Value"], params)
    qc = [
        {"Metric": "Run_status", "Value": status},
        {"Metric": "QC_failures", "Value": "NONE" if not failures else ";".join(failures)},
        {"Metric": "Metadata_species", "Value": len(metadata)},
        {"Metric": "Intron_table_species", "Value": len(input_species)},
        {"Metric": "Cestoda_species", "Value": cestoda_n},
        {"Metric": "Trematoda_species", "Value": trematoda_n},
        {"Metric": "Input_intron_rows", "Value": stats["Input_intron_rows"]},
        {"Metric": "Unique_introns", "Value": len(seen_introns)},
        {"Metric": "Duplicate_intron_rows", "Value": stats["Duplicate_intron_rows"]},
        {"Metric": "Gene_units", "Value": len(manifest)},
        {"Metric": "Focal_gene_units", "Value": len(focal)},
        {"Metric": "Protein_length_mapping_fraction_focal", "Value": f"{length_fraction:.6f}"},
        {"Metric": "Orthogroup_mapping_fraction_focal", "Value": f"{og_fraction:.6f}"},
        {"Metric": "Proteome_FASTA_files", "Value": len(fasta_files)},
        {"Metric": "Orthogroups_species_columns", "Value": len(og_columns)},
        {"Metric": "Conflict_rows", "Value": len(conflict_rows)},
        {"Metric": "Interpretation", "Value": "inputs_ready_for_matched_function_and_expression_analysis"},
    ]
    write_tsv(str(prefix) + "_run_qc.tsv", ["Metric", "Value"], qc)
    for row in qc:
        print(f"{row['Metric']}\t{row['Value']}")
    if status != "PASS":
        raise RuntimeError("50-species peak-window function inputs require review: " + ";".join(failures))


if __name__ == "__main__":
    main()
