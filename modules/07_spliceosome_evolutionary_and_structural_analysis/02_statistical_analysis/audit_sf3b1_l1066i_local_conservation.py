#!/usr/bin/env python3
"""Audit the local alignment and lineage conservation of human SF3B1 L1066."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path):
    records, name, seq = {}, None, []
    with Path(path).open(encoding="utf-8-sig") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in records:
                        raise ValueError(f"Duplicate FASTA label: {name}")
                    records[name] = "".join(seq).upper()
                name, seq = line[1:].split()[0], []
            elif name is None:
                raise ValueError("Sequence encountered before first FASTA header")
            else:
                seq.append(line)
    if name is not None:
        if name in records:
            raise ValueError(f"Duplicate FASTA label: {name}")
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


def fmt(value, digits=6):
    return "NA" if value is None else f"{value:.{digits}f}"


def human_coordinate_map(sequence):
    pos_to_col, position = {}, 0
    for column, residue in enumerate(sequence, start=1):
        if residue in AA:
            position += 1
            pos_to_col[position] = column
    return pos_to_col, position


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alignment", required=True,
                        help="SF3B1 alignment augmented with canonical human O75533")
    parser.add_argument("--species-meta", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--human-label", default="O75533_HUMAN_SF3B1")
    parser.add_argument("--human-position", type=int, default=1066)
    parser.add_argument("--expected-human-length", type=int, default=1304)
    parser.add_argument("--window-radius", type=int, default=15)
    parser.add_argument("--focal-group", default="Cestoda")
    parser.add_argument("--expected-focal-residue", default="I")
    parser.add_argument("--ancestral-residue", default="L")
    parser.add_argument("--minimum-callable-fraction", type=float, default=0.80)
    parser.add_argument("--minimum-focal-frequency", type=float, default=0.90)
    args = parser.parse_args()

    alignment = read_fasta(args.alignment)
    meta = read_tsv(args.species_meta)
    if not alignment or not meta:
        raise ValueError("Alignment or species metadata is empty")
    if args.human_label not in alignment:
        raise ValueError(f"Human label absent from alignment: {args.human_label}")
    if args.expected_focal_residue not in AA or args.ancestral_residue not in AA:
        raise ValueError("Expected residues must be standard amino-acid symbols")
    lengths = {len(s) for s in alignment.values()}
    if len(lengths) != 1:
        raise ValueError("Alignment sequences have unequal lengths")

    required = {"Species", "Group"}
    if not required.issubset(meta[0]):
        raise ValueError(f"Species metadata lacks columns: {sorted(required-set(meta[0]))}")
    group_by_species = {}
    for row in meta:
        species = row["Species"]
        if species in group_by_species:
            raise ValueError(f"Duplicate species metadata: {species}")
        group_by_species[species] = row["Group"]

    human = alignment[args.human_label]
    pos_to_col, observed_human_length = human_coordinate_map(human)
    if observed_human_length != args.expected_human_length:
        raise ValueError(
            f"Expected human SF3B1 length {args.expected_human_length}; "
            f"observed {observed_human_length}"
        )
    if args.human_position not in pos_to_col:
        raise ValueError(f"Human position outside sequence: {args.human_position}")
    focal_col = pos_to_col[args.human_position]
    human_residue = human[focal_col - 1]
    if human_residue != args.ancestral_residue:
        raise ValueError(
            f"Human residue mismatch at {args.human_position}: "
            f"expected {args.ancestral_residue}, observed {human_residue}"
        )

    start_pos = max(1, args.human_position - args.window_radius)
    end_pos = min(observed_human_length, args.human_position + args.window_radius)
    start_col, end_col = pos_to_col[start_pos], pos_to_col[end_pos]
    expected_species = set(group_by_species)
    alignment_species = set(alignment) - {args.human_label}
    conflicts = []
    for species in sorted(expected_species - alignment_species):
        conflicts.append({"Species": species, "Reason": "MISSING_FROM_ALIGNMENT", "Detail": "NA"})
    for label in sorted(alignment_species - expected_species):
        conflicts.append({"Species": label, "Reason": "ABSENT_FROM_METADATA", "Detail": "NA"})

    species_rows = []
    group_residues = defaultdict(list)
    for species in sorted(expected_species):
        if species not in alignment:
            continue
        seq = alignment[species]
        residue = seq[focal_col - 1]
        callable_site = residue in AA
        aligned_context = seq[start_col - 1:end_col]
        human_context = human[start_col - 1:end_col]
        comparable = sum(a in AA and h in AA for a, h in zip(aligned_context, human_context))
        human_window_residues = sum(h in AA for h in human_context)
        comparable_fraction = comparable / human_window_residues if human_window_residues else 0.0
        context_status = "PASS" if callable_site and comparable_fraction >= args.minimum_callable_fraction else "LOW_COVERAGE"
        if callable_site:
            group_residues[group_by_species[species]].append(residue)
        species_rows.append({
            "Species": species,
            "Group": group_by_species[species],
            "Human_position": args.human_position,
            "Alignment_column_1based": focal_col,
            "Residue": residue if callable_site else "NA",
            "Site_callable": "YES" if callable_site else "NO",
            "Expected_focal_residue": args.expected_focal_residue if group_by_species[species] == args.focal_group else "NA",
            "Matches_expected_focal_residue": (
                "YES" if group_by_species[species] == args.focal_group and residue == args.expected_focal_residue
                else "NO" if group_by_species[species] == args.focal_group and callable_site
                else "NA"
            ),
            "Human_window_start": start_pos,
            "Human_window_end": end_pos,
            "Comparable_window_residues": comparable,
            "Human_window_residues": human_window_residues,
            "Comparable_window_fraction": fmt(comparable_fraction),
            "Local_alignment_QC": context_status,
            "Aligned_local_context": aligned_context,
        })

    group_rows = []
    for group in sorted(set(group_by_species.values())):
        total = sum(1 for s in expected_species if group_by_species[s] == group)
        residues = group_residues[group]
        counts = Counter(residues)
        callable_n = len(residues)
        top_residue, top_n = (counts.most_common(1)[0] if counts else ("NA", 0))
        focal_n = counts.get(args.expected_focal_residue, 0)
        group_rows.append({
            "Group": group,
            "Species_total": total,
            "Site_callable_species": callable_n,
            "Callable_fraction": fmt(callable_n / total if total else 0.0),
            "Major_residue": top_residue,
            "Major_residue_count": top_n,
            "Major_residue_frequency": fmt(top_n / callable_n if callable_n else None),
            "Expected_focal_residue": args.expected_focal_residue,
            "Expected_focal_residue_count": focal_n,
            "Expected_focal_residue_frequency": fmt(focal_n / callable_n if callable_n else None),
            "Residue_counts": ";".join(f"{aa}:{n}" for aa, n in sorted(counts.items())) or "NA",
        })

    focal_total = sum(1 for s in expected_species if group_by_species[s] == args.focal_group)
    focal_residues = group_residues[args.focal_group]
    focal_callable = len(focal_residues)
    focal_expected = sum(r == args.expected_focal_residue for r in focal_residues)
    callable_fraction = focal_callable / focal_total if focal_total else 0.0
    focal_frequency = focal_expected / focal_callable if focal_callable else 0.0
    low_context = sum(r["Local_alignment_QC"] != "PASS" for r in species_rows
                      if r["Group"] == args.focal_group)
    failures = []
    if focal_total == 0:
        failures.append("FOCAL_GROUP_ABSENT")
    if callable_fraction < args.minimum_callable_fraction:
        failures.append("LOW_FOCAL_CALLABLE_FRACTION")
    if focal_frequency < args.minimum_focal_frequency:
        failures.append("FOCAL_RESIDUE_NOT_FIXED")
    # A component-specific canonical alignment may legitimately omit species
    # without a usable orthologue.  Those omissions are documented but are not
    # fatal.  In contrast, an alignment label absent from the authoritative
    # metadata indicates a genuine identity mismatch and remains fatal.
    fatal_conflicts = [r for r in conflicts if r["Reason"] == "ABSENT_FROM_METADATA"]
    excluded_species = [r for r in conflicts if r["Reason"] == "MISSING_FROM_ALIGNMENT"]
    if fatal_conflicts:
        failures.append("ALIGNMENT_METADATA_CONFLICT")
    run_status = "PASS" if not failures else "REVIEW_REQUIRED"

    mapping_rows = [{
        "Human_label": args.human_label,
        "Observed_human_length": observed_human_length,
        "Human_position": args.human_position,
        "Human_residue": human_residue,
        "Alignment_column_1based": focal_col,
        "Window_radius": args.window_radius,
        "Human_window_start": start_pos,
        "Human_window_end": end_pos,
        "Alignment_window_start_column": start_col,
        "Alignment_window_end_column": end_col,
        "Human_aligned_context": human[start_col - 1:end_col],
    }]
    parameters = [
        {"Parameter": "Alignment", "Value": str(Path(args.alignment).resolve())},
        {"Parameter": "Species_metadata", "Value": str(Path(args.species_meta).resolve())},
        {"Parameter": "Human_position", "Value": str(args.human_position)},
        {"Parameter": "Window_radius", "Value": str(args.window_radius)},
        {"Parameter": "Focal_group", "Value": args.focal_group},
        {"Parameter": "Expected_focal_residue", "Value": args.expected_focal_residue},
        {"Parameter": "Minimum_callable_fraction", "Value": str(args.minimum_callable_fraction)},
        {"Parameter": "Minimum_focal_frequency", "Value": str(args.minimum_focal_frequency)},
    ]
    qc_rows = [
        {"Metric": "Run_status", "Value": run_status},
        {"Metric": "QC_failures", "Value": ";".join(failures) if failures else "NONE"},
        {"Metric": "Alignment_sequences_excluding_human", "Value": len(alignment_species)},
        {"Metric": "Metadata_species", "Value": len(expected_species)},
        {"Metric": "Focal_group", "Value": args.focal_group},
        {"Metric": "Focal_species_total", "Value": focal_total},
        {"Metric": "Focal_site_callable", "Value": focal_callable},
        {"Metric": "Focal_callable_fraction", "Value": fmt(callable_fraction)},
        {"Metric": "Focal_expected_residue", "Value": args.expected_focal_residue},
        {"Metric": "Focal_expected_residue_count", "Value": focal_expected},
        {"Metric": "Focal_expected_residue_frequency", "Value": fmt(focal_frequency)},
        {"Metric": "Focal_low_context_species", "Value": low_context},
        {"Metric": "Conflict_rows", "Value": len(conflicts)},
        {"Metric": "Documented_species_exclusions", "Value": len(excluded_species)},
        {"Metric": "Fatal_identity_conflicts", "Value": len(fatal_conflicts)},
        {"Metric": "Interpretation", "Value": "alignment_and_conservation_QC_not_functional_causality"},
    ]

    prefix = args.out_prefix
    write_tsv(prefix + "_analysis_parameters.tsv", parameters, ["Parameter", "Value"])
    write_tsv(prefix + "_human_coordinate_mapping.tsv", mapping_rows, list(mapping_rows[0]))
    write_tsv(prefix + "_species_local_context.tsv", species_rows, list(species_rows[0]))
    write_tsv(prefix + "_group_residue_summary.tsv", group_rows, list(group_rows[0]))
    write_tsv(prefix + "_conflicts.tsv", conflicts, ["Species", "Reason", "Detail"])
    write_tsv(prefix + "_run_qc.tsv", qc_rows, ["Metric", "Value"])

    for row in qc_rows:
        print(f"{row['Metric']}\t{row['Value']}")
    if run_status != "PASS":
        raise RuntimeError("SF3B1 L1066I local conservation audit requires review: " + ";".join(failures))


if __name__ == "__main__":
    main()
