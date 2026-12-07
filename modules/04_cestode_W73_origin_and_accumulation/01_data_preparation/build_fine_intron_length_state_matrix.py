#!/usr/bin/env python3
"""Split the residual O intron state into short, middle, and long classes.

The script reuses the strict A/34/73/O/? matrix and the SQLite length index
created by build_unbiased_joint_intron_matrix.py.  It does not select sites by
their length outcome and therefore preserves the original strict site universe.

Fine states (default peak windows)
----------------------------------
A   callable intron absence
S   present, resolved length < 30 bp
34  present, resolved length 30--39 bp
M   present, resolved length 40--67 bp
73  present, resolved length 68--78 bp
L   present, resolved length > 78 bp
?   missing, uncallable, or unresolved/ambiguous length
"""

import argparse
import csv
import math
import os
import sqlite3
import sys
from collections import Counter, defaultdict


META = [
    "Homologous_site_ID",
    "Orthogroup",
    "Alignment_position",
    "Intron_phase",
    "Homology_confidence",
]
COARSE_STATES = {"A", "34", "73", "O", "?"}
FINE_STATES = ("A", "S", "34", "M", "73", "L", "?")
PRESENT_FINE = {"S", "34", "M", "73", "L"}
MISSING_LENGTH = {"", "NA", "N/A", ".", "NAN", "NONE", "NULL", "?"}
PAYLOAD_SEP = "\x1f"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Split O into S/M/L while preserving the strict site set."
    )
    parser.add_argument("--strict-matrix", required=True)
    parser.add_argument("--length-db", required=True)
    parser.add_argument("--species-meta", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--peak34-low", type=int, default=30)
    parser.add_argument("--peak34-high", type=int, default=39)
    parser.add_argument("--peak73-low", type=int, default=68)
    parser.add_argument("--peak73-high", type=int, default=78)
    parser.add_argument("--cell-consensus", type=float, default=0.70)
    parser.add_argument("--progress-every", type=int, default=100000)
    args = parser.parse_args()
    if args.peak34_low > args.peak34_high:
        parser.error("Invalid 34-bp peak interval")
    if args.peak34_high >= args.peak73_low:
        parser.error("34-bp and 73-bp peak intervals overlap")
    if args.peak73_low > args.peak73_high:
        parser.error("Invalid 73-bp peak interval")
    if not 0 < args.cell_consensus <= 1:
        parser.error("--cell-consensus must be in (0,1]")
    if args.progress_every < 0:
        parser.error("--progress-every cannot be negative")
    return args


def ensure_parent(path):
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def read_species_meta(path):
    species = []
    groups = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise RuntimeError("Empty species metadata: {}".format(path))
        normalized = [x.strip().lower() for x in header]
        sp_index = normalized.index("species") if "species" in normalized else 0
        group_index = normalized.index("group") if "group" in normalized else 1
        for line_number, row in enumerate(reader, 2):
            if not row or not any(x.strip() for x in row):
                continue
            if max(sp_index, group_index) >= len(row):
                raise RuntimeError("Short species metadata row at line {}".format(line_number))
            sp = row[sp_index].strip()
            group = row[group_index].strip()
            if not sp or not group:
                raise RuntimeError("Blank species/group at line {}".format(line_number))
            if sp in groups:
                raise RuntimeError("Duplicate species in metadata: {}".format(sp))
            species.append(sp)
            groups[sp] = group
    if not species:
        raise RuntimeError("No species in metadata")
    return species, groups


def parse_lengths(cell):
    text = cell.strip()
    if text.upper() in MISSING_LENGTH:
        return [], None
    values = []
    for token in text.split("|"):
        token = token.strip()
        if token.upper() in MISSING_LENGTH:
            return [], "MISSING_TOKEN_MIXED_WITH_LENGTHS"
        try:
            value_float = float(token)
            value = int(value_float)
        except ValueError:
            return [], "INVALID_LENGTH_TOKEN"
        if not math.isfinite(value_float) or value_float != value or value <= 0:
            return [], "INVALID_POSITIVE_INTEGER_LENGTH"
        values.append(value)
    return values, None


def detailed_bin(value, args):
    if args.peak34_low <= value <= args.peak34_high:
        return "34"
    if args.peak73_low <= value <= args.peak73_high:
        return "73"
    if value < args.peak34_low:
        return "S"
    if value < args.peak73_low:
        return "M"
    return "L"


def classify_lengths(lengths, args):
    if not lengths:
        return "?", None, 0.0
    counts = Counter(detailed_bin(value, args) for value in lengths)
    ranked = counts.most_common()
    dominant, count = ranked[0]
    fraction = count / len(lengths)
    tied = len(ranked) > 1 and ranked[1][1] == count
    if tied or fraction < args.cell_consensus:
        return "?", "AMBIGUOUS_FINE_LENGTH", fraction
    return dominant, None, fraction


def coarse_of(fine):
    if fine in {"A", "34", "73", "?"}:
        return fine
    if fine in {"S", "M", "L"}:
        return "O"
    raise RuntimeError("Unknown fine state: {}".format(fine))


def write_tsv(path, fields, rows):
    ensure_parent(path)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    species_meta, groups = read_species_meta(args.species_meta)
    if not os.path.exists(args.length_db):
        raise RuntimeError("Length index not found: {}".format(args.length_db))

    matrix_path = args.out_prefix + "_fine_matrix.tsv"
    conflicts_path = args.out_prefix + "_conflicts.tsv"
    state_counts_path = args.out_prefix + "_state_counts.tsv"
    run_qc_path = args.out_prefix + "_run_qc.tsv"
    ensure_parent(matrix_path)

    con = sqlite3.connect("file:{}?mode=ro".format(os.path.abspath(args.length_db)), uri=True)
    lookup = con.cursor()
    global_counts = Counter()
    species_counts = {sp: Counter() for sp in species_meta}
    group_counts = defaultdict(Counter)
    conflict_counts = Counter()
    site_count = 0
    db_missing = 0

    try:
        with open(args.strict_matrix, "r", encoding="utf-8-sig", newline="") as source, open(
            matrix_path, "w", encoding="utf-8", newline=""
        ) as matrix_handle, open(conflicts_path, "w", encoding="utf-8", newline="") as conflict_handle:
            reader = csv.DictReader(source, delimiter="\t")
            if reader.fieldnames is None:
                raise RuntimeError("Empty strict matrix: {}".format(args.strict_matrix))
            missing_meta = [name for name in META if name not in reader.fieldnames]
            if missing_meta:
                raise RuntimeError("Strict matrix missing columns: {}".format(",".join(missing_meta)))
            matrix_species = [name for name in reader.fieldnames if name not in META]
            if matrix_species != species_meta:
                raise RuntimeError(
                    "Species order mismatch between strict matrix and metadata; "
                    "matrix_count={}, metadata_count={}".format(len(matrix_species), len(species_meta))
                )

            matrix_writer = csv.DictWriter(
                matrix_handle, fieldnames=META + matrix_species, delimiter="\t",
                lineterminator="\n"
            )
            matrix_writer.writeheader()
            conflict_fields = [
                "Homologous_site_ID", "Species", "Conflict", "Coarse_state",
                "Fine_state", "Raw_lengths", "Dominant_fraction"
            ]
            conflict_writer = csv.DictWriter(
                conflict_handle, fieldnames=conflict_fields, delimiter="\t",
                lineterminator="\n"
            )
            conflict_writer.writeheader()

            for line_number, row in enumerate(reader, 2):
                site = row["Homologous_site_ID"].strip()
                if not site:
                    raise RuntimeError("Blank site ID at strict matrix line {}".format(line_number))
                record = lookup.execute(
                    "SELECT orthogroup,alignment_position,intron_phase,homology_confidence,payload "
                    "FROM lengths WHERE site_id=?", (site,)
                ).fetchone()
                if record is None:
                    db_missing += 1
                    raise RuntimeError("Strict site absent from length index: {}".format(site))
                expected_meta = [row[name] for name in META[1:]]
                if list(record[:4]) != expected_meta:
                    raise RuntimeError("Metadata mismatch for site {}".format(site))
                length_cells = record[4].split(PAYLOAD_SEP)
                if len(length_cells) != len(matrix_species):
                    raise RuntimeError("Corrupt length payload for site {}".format(site))

                output = {name: row[name] for name in META}
                for sp_index, sp in enumerate(matrix_species):
                    coarse = row[sp].strip()
                    if coarse not in COARSE_STATES:
                        raise RuntimeError(
                            "Invalid coarse state {!r} for {} at site {}".format(coarse, sp, site)
                        )
                    raw_lengths = length_cells[sp_index]
                    if coarse in {"A", "?"}:
                        fine = coarse
                    else:
                        lengths, error = parse_lengths(raw_lengths)
                        if error:
                            fine, fraction = "?", 0.0
                            conflict = error
                        else:
                            fine, conflict, fraction = classify_lengths(lengths, args)
                        if conflict:
                            conflict_counts[conflict] += 1
                            conflict_writer.writerow({
                                "Homologous_site_ID": site, "Species": sp,
                                "Conflict": conflict, "Coarse_state": coarse,
                                "Fine_state": fine, "Raw_lengths": raw_lengths,
                                "Dominant_fraction": "{:.6f}".format(fraction),
                            })
                        if fine == "?" or coarse_of(fine) != coarse:
                            label = "FINE_COARSE_MISMATCH"
                            conflict_counts[label] += 1
                            conflict_writer.writerow({
                                "Homologous_site_ID": site, "Species": sp,
                                "Conflict": label, "Coarse_state": coarse,
                                "Fine_state": fine, "Raw_lengths": raw_lengths,
                                "Dominant_fraction": "{:.6f}".format(fraction),
                            })
                            raise RuntimeError(
                                "Fine/coarse reconciliation failed for {} at site {}".format(sp, site)
                            )
                    output[sp] = fine
                    global_counts[fine] += 1
                    species_counts[sp][fine] += 1
                    group_counts[groups[sp]][fine] += 1
                matrix_writer.writerow(output)
                site_count += 1
                if args.progress_every and site_count % args.progress_every == 0:
                    print("[fine matrix] {:,} sites".format(site_count), flush=True)
    finally:
        con.close()

    count_rows = []
    for sp in species_meta:
        row = {"Level": "Species", "Name": sp, "Group": groups[sp]}
        row.update({"State_{}".format(state): species_counts[sp][state] for state in FINE_STATES})
        row["Total_cells"] = sum(species_counts[sp].values())
        count_rows.append(row)
    for group in sorted(group_counts):
        row = {"Level": "Group", "Name": group, "Group": group}
        row.update({"State_{}".format(state): group_counts[group][state] for state in FINE_STATES})
        row["Total_cells"] = sum(group_counts[group].values())
        count_rows.append(row)
    count_fields = ["Level", "Name", "Group", "Total_cells"] + [
        "State_{}".format(state) for state in FINE_STATES
    ]
    write_tsv(state_counts_path, count_fields, count_rows)

    expected_cells = site_count * len(species_meta)
    observed_cells = sum(global_counts.values())
    qc_rows = [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "Strict_matrix", "Value": os.path.abspath(args.strict_matrix)},
        {"Metric": "Length_db", "Value": os.path.abspath(args.length_db)},
        {"Metric": "Species_meta", "Value": os.path.abspath(args.species_meta)},
        {"Metric": "Sites", "Value": site_count},
        {"Metric": "Species", "Value": len(species_meta)},
        {"Metric": "Expected_cells", "Value": expected_cells},
        {"Metric": "Observed_cells", "Value": observed_cells},
        {"Metric": "Cell_reconciliation", "Value": "PASS" if expected_cells == observed_cells else "FAIL"},
        {"Metric": "Peak34_window", "Value": "{}-{}".format(args.peak34_low, args.peak34_high)},
        {"Metric": "Peak73_window", "Value": "{}-{}".format(args.peak73_low, args.peak73_high)},
        {"Metric": "Short_S", "Value": "<{}".format(args.peak34_low)},
        {"Metric": "Middle_M", "Value": "{}-{}".format(args.peak34_high + 1, args.peak73_low - 1)},
        {"Metric": "Long_L", "Value": ">{}".format(args.peak73_high)},
        {"Metric": "Cell_consensus", "Value": args.cell_consensus},
        {"Metric": "Length_db_missing_sites", "Value": db_missing},
        {"Metric": "Conflict_rows", "Value": sum(conflict_counts.values())},
    ]
    for state in FINE_STATES:
        qc_rows.append({"Metric": "Cells_{}".format(state), "Value": global_counts[state]})
    for reason in sorted(conflict_counts):
        qc_rows.append({"Metric": "Conflict_{}".format(reason), "Value": conflict_counts[reason]})
    write_tsv(run_qc_path, ["Metric", "Value"], qc_rows)

    if expected_cells != observed_cells:
        raise RuntimeError("Cell reconciliation failed")
    print(
        "PASS: {:,} strict sites, {} species; S={:,}, M={:,}, L={:,}.".format(
            site_count, len(species_meta), global_counts["S"],
            global_counts["M"], global_counts["L"]
        ),
        flush=True,
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write("ERROR: {}\n".format(exc))
        sys.exit(1)
