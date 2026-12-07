#!/usr/bin/env python3
"""Compress fine intron states for ascertainment-aware CTMC/ASR analysis.

Fine exact states are A, S, 34, M, 73 and L.  A cell known to contain an
intron but lacking a resolved length is encoded as P and permits all five
present states.  A truly uncallable cell is encoded as ? and permits all six
states.  This distinction is recovered from the original determinability
matrix and must not be discarded during ancestral reconstruction.
"""

import argparse
import csv
import os
import sys
from collections import Counter


META = [
    "Homologous_site_ID",
    "Orthogroup",
    "Alignment_position",
    "Intron_phase",
    "Homology_confidence",
]
INPUT_STATES = {"A", "S", "34", "M", "73", "L", "?"}
DET_STATES = {"PRESENT", "ABSENT", "OG_ABSENT", "UNKNOWN"}
ENCODE = {
    "A": "A", "S": "S", "34": "B", "M": "M", "73": "C",
    "L": "L", "P": "P", "?": "?",
}
EXACT_CODES = {"A", "S", "B", "M", "C", "L"}
PRESENT_CODES = {"S", "B", "M", "C", "L", "P"}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Prepare six-state fine-length CTMC patterns and site map."
    )
    parser.add_argument("--fine-matrix", required=True)
    parser.add_argument("--determinability-matrix", required=True)
    parser.add_argument("--tip-order", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--progress-every", type=int, default=100000)
    parser.add_argument("--max-sites", type=int, default=None,
                        help="Testing only: use at most the first N fine-matrix sites.")
    args = parser.parse_args()
    if args.progress_every < 0:
        parser.error("--progress-every cannot be negative")
    if args.max_sites is not None and args.max_sites <= 0:
        parser.error("--max-sites must be positive")
    return args


def ensure_parent(path):
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def read_header(handle, path):
    line = handle.readline()
    if not line:
        raise RuntimeError("Empty TSV: {}".format(path))
    header = line.rstrip("\r\n").split("\t")
    if len(header) != len(set(header)):
        raise RuntimeError("Duplicate columns in {}".format(path))
    return header, {name: i for i, name in enumerate(header)}


def require_columns(path, header, required):
    missing = [name for name in required if name not in header]
    if missing:
        raise RuntimeError("{} missing columns: {}".format(path, ",".join(missing)))


def load_tip_order(path):
    species = []
    groups = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        require_columns(path, fields, ["Tip_index", "Species", "Group"])
        expected = 1
        for row in reader:
            try:
                index = int(row["Tip_index"])
            except ValueError:
                raise RuntimeError("Invalid Tip_index in {}".format(path))
            if index != expected:
                raise RuntimeError("Tip_index is not consecutive at {}".format(index))
            sp = row["Species"].strip()
            group = row["Group"].strip()
            if not sp or not group or sp in groups:
                raise RuntimeError("Invalid or duplicate species in tip order: {}".format(sp))
            species.append(sp)
            groups[sp] = group
            expected += 1
    if not species:
        raise RuntimeError("Empty tip order")
    return species, groups


def scan_selected_sites(path, species, max_sites):
    selected = set()
    with open(path, "r", encoding="utf-8-sig", buffering=32 * 1024 * 1024) as handle:
        header, index = read_header(handle, path)
        require_columns(path, header, META + species)
        matrix_species = [x for x in header if x not in META]
        if matrix_species != species:
            raise RuntimeError("Species order mismatch in fine matrix")
        for line_number, line in enumerate(handle, 2):
            if max_sites is not None and len(selected) >= max_sites:
                break
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise RuntimeError("Fine matrix field-count mismatch at line {}".format(line_number))
            site = fields[index["Homologous_site_ID"]].strip()
            if not site or site in selected:
                raise RuntimeError("Blank or duplicate fine-matrix site at line {}".format(line_number))
            selected.add(site)
    if not selected:
        raise RuntimeError("No selected fine-matrix sites")
    return selected


def load_determinability_masks(path, selected, species, progress_every):
    masks = {}
    scanned = 0
    invalid = []
    with open(path, "r", encoding="utf-8-sig", buffering=32 * 1024 * 1024) as handle:
        header, index = read_header(handle, path)
        require_columns(path, header, META + species)
        matrix_species = [x for x in header if x not in META]
        if matrix_species != species:
            raise RuntimeError("Species order mismatch in determinability matrix")
        for line_number, line in enumerate(handle, 2):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise RuntimeError("Determinability field-count mismatch at line {}".format(line_number))
            scanned += 1
            site = fields[index["Homologous_site_ID"]].strip()
            if site not in selected:
                if progress_every and scanned % progress_every == 0:
                    print("[determinability] {:,} rows scanned; {:,} selected loaded".format(
                        scanned, len(masks)), flush=True)
                continue
            if site in masks:
                raise RuntimeError("Duplicate selected determinability site: {}".format(site))
            present_mask = 0
            absent_mask = 0
            for i, sp in enumerate(species):
                value = fields[index[sp]].strip().upper()
                if value not in DET_STATES:
                    invalid.append((line_number, site, sp, value))
                    continue
                if value == "PRESENT":
                    present_mask |= 1 << i
                elif value == "ABSENT":
                    absent_mask |= 1 << i
            masks[site] = (present_mask, absent_mask)
            if progress_every and scanned % progress_every == 0:
                print("[determinability] {:,} rows scanned; {:,} selected loaded".format(
                    scanned, len(masks)), flush=True)
    missing = selected - set(masks)
    if missing:
        raise RuntimeError("{} selected sites missing from determinability matrix; first={}".format(
            len(missing), next(iter(missing))))
    return masks, scanned, invalid


def write_tsv(path, fields, rows):
    ensure_parent(path)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    species, groups = load_tip_order(args.tip_order)
    selected = scan_selected_sites(args.fine_matrix, species, args.max_sites)
    masks, det_scanned, invalid_det = load_determinability_masks(
        args.determinability_matrix, selected, species, args.progress_every
    )

    pattern_lookup = {}
    patterns = []
    total_counts = Counter()
    hard_conflicts = len(invalid_det)
    partial_present = 0
    fully_missing = 0
    sites_without_present = 0
    site_map_path = args.out_prefix + "_site_to_pattern.tsv"
    conflict_path = args.out_prefix + "_conflicts.tsv"
    ensure_parent(site_map_path)

    with open(site_map_path, "w", encoding="utf-8", newline="") as map_handle, open(
        conflict_path, "w", encoding="utf-8", newline=""
    ) as conflict_handle, open(
        args.fine_matrix, "r", encoding="utf-8-sig", buffering=32 * 1024 * 1024
    ) as matrix_handle:
        map_writer = csv.DictWriter(map_handle, fieldnames=META + ["Pattern_ID"],
                                    delimiter="\t", lineterminator="\n")
        conflict_fields = ["Line", "Homologous_site_ID", "Species", "Fine_state",
                           "Determinability_class", "Conflict"]
        conflict_writer = csv.DictWriter(conflict_handle, fieldnames=conflict_fields,
                                         delimiter="\t", lineterminator="\n")
        map_writer.writeheader()
        conflict_writer.writeheader()
        for line_number, site, sp, value in invalid_det:
            conflict_writer.writerow({
                "Line": line_number, "Homologous_site_ID": site, "Species": sp,
                "Fine_state": "NA", "Determinability_class": value,
                "Conflict": "INVALID_DETERMINABILITY_STATE",
            })

        header, index = read_header(matrix_handle, args.fine_matrix)
        processed = 0
        for line_number, line in enumerate(matrix_handle, 2):
            if args.max_sites is not None and processed >= args.max_sites:
                break
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise RuntimeError("Fine matrix field-count mismatch at line {}".format(line_number))
            site = fields[index["Homologous_site_ID"]].strip()
            present_mask, absent_mask = masks[site]
            if present_mask == 0:
                sites_without_present += 1
            codes = []
            for i, sp in enumerate(species):
                state = fields[index[sp]].strip().upper()
                if state not in INPUT_STATES:
                    conflict_writer.writerow({
                        "Line": line_number, "Homologous_site_ID": site, "Species": sp,
                        "Fine_state": state, "Determinability_class": "NA",
                        "Conflict": "INVALID_FINE_STATE",
                    })
                    hard_conflicts += 1
                    state = "?"
                is_present = bool(present_mask & (1 << i))
                is_absent = bool(absent_mask & (1 << i))
                model_state = "P" if state == "?" and is_present else state
                if model_state == "P":
                    partial_present += 1
                if is_present and model_state == "A":
                    conflict = "PRESENT_BUT_FINE_A"
                elif is_absent and model_state != "A":
                    conflict = "ABSENT_BUT_FINE_NOT_A"
                elif (not is_present) and model_state in {"S", "34", "M", "73", "L", "P"}:
                    conflict = "NON_PRESENT_BUT_FINE_PRESENT"
                else:
                    conflict = None
                if conflict:
                    conflict_writer.writerow({
                        "Line": line_number, "Homologous_site_ID": site, "Species": sp,
                        "Fine_state": model_state,
                        "Determinability_class": (
                            "PRESENT" if is_present else "ABSENT" if is_absent else "MISSING"
                        ), "Conflict": conflict,
                    })
                    hard_conflicts += 1
                code = ENCODE[model_state]
                codes.append(code)
                total_counts[code] += 1
                if code == "?":
                    fully_missing += 1

            pattern = "".join(codes)
            if pattern not in pattern_lookup:
                pattern_id = "FP{:07d}".format(len(patterns) + 1)
                pattern_lookup[pattern] = len(patterns)
                patterns.append({
                    "Pattern_ID": pattern_id,
                    "Weight": 0,
                    "Representative_site_ID": site,
                    "Encoded_pattern": pattern,
                })
            summary = patterns[pattern_lookup[pattern]]
            summary["Weight"] += 1
            pattern_id = summary["Pattern_ID"]
            metadata = {name: fields[index[name]] for name in META}
            metadata["Pattern_ID"] = pattern_id
            map_writer.writerow(metadata)
            processed += 1
            if args.progress_every and processed % args.progress_every == 0:
                print("[patterns] {:,} sites; {:,} unique patterns".format(
                    processed, len(patterns)), flush=True)

    del masks
    if hard_conflicts:
        raise RuntimeError("{} hard state/determinability conflicts".format(hard_conflicts))

    pattern_fields = [
        "Pattern_ID", "Weight", "Representative_site_ID", "Encoded_pattern",
        "Exact_A", "Exact_S", "Exact_34", "Exact_M", "Exact_73", "Exact_L",
        "Partial_present_P", "Fully_missing", "Constrained_tips",
        "Exact_state_count", "Ascertainment_non_A_guaranteed",
    ] + species
    pattern_rows = []
    for summary in patterns:
        codes = list(summary["Encoded_pattern"])
        counts = Counter(codes)
        row = dict(summary)
        row.update({
            "Exact_A": counts["A"], "Exact_S": counts["S"],
            "Exact_34": counts["B"], "Exact_M": counts["M"],
            "Exact_73": counts["C"], "Exact_L": counts["L"],
            "Partial_present_P": counts["P"], "Fully_missing": counts["?"],
            "Constrained_tips": len(species) - counts["?"],
            "Exact_state_count": sum(counts[x] > 0 for x in EXACT_CODES),
            "Ascertainment_non_A_guaranteed": (
                "YES" if any(code in PRESENT_CODES for code in codes) else "NO"
            ),
        })
        row.update({sp: code for sp, code in zip(species, codes)})
        pattern_rows.append(row)
    write_tsv(args.out_prefix + "_patterns.tsv", pattern_fields, pattern_rows)

    state_rows = []
    labels = [
        ("A", "A"), ("S", "S"), ("B", "34"), ("M", "M"),
        ("C", "73"), ("L", "L"), ("P", "P"), ("?", "?")
    ]
    for code, label in labels:
        state_rows.append({"Code": code, "State": label, "Cell_count": total_counts[code]})
    write_tsv(args.out_prefix + "_state_counts.tsv",
              ["Code", "State", "Cell_count"], state_rows)

    encoding_rows = [
        {"Code": "A", "Meaning": "callable intron absence", "Allowed_states": "A"},
        {"Code": "S", "Meaning": "present length <30 bp", "Allowed_states": "S"},
        {"Code": "B", "Meaning": "present 30-39 bp peak class", "Allowed_states": "34"},
        {"Code": "M", "Meaning": "present length 40-67 bp", "Allowed_states": "M"},
        {"Code": "C", "Meaning": "present 68-78 bp peak class", "Allowed_states": "73"},
        {"Code": "L", "Meaning": "present length >78 bp", "Allowed_states": "L"},
        {"Code": "P", "Meaning": "present but length unresolved", "Allowed_states": "S|34|M|73|L"},
        {"Code": "?", "Meaning": "fully missing or uncallable", "Allowed_states": "A|S|34|M|73|L"},
    ]
    write_tsv(args.out_prefix + "_state_encoding.tsv",
              ["Code", "Meaning", "Allowed_states"], encoding_rows)

    guaranteed_patterns = sum(
        row["Weight"] for row in pattern_rows
        if row["Ascertainment_non_A_guaranteed"] == "YES"
    )
    site_count = sum(row["Weight"] for row in pattern_rows)
    qc_rows = [
        {"Metric": "Run_status", "Value": "TESTING_ONLY" if args.max_sites else "PASS"},
        {"Metric": "Fine_matrix", "Value": os.path.abspath(args.fine_matrix)},
        {"Metric": "Determinability_matrix", "Value": os.path.abspath(args.determinability_matrix)},
        {"Metric": "Tip_order", "Value": os.path.abspath(args.tip_order)},
        {"Metric": "Sites", "Value": site_count},
        {"Metric": "Species", "Value": len(species)},
        {"Metric": "Unique_patterns", "Value": len(patterns)},
        {"Metric": "Pattern_weight_sum", "Value": site_count},
        {"Metric": "Compression_ratio_sites_per_pattern", "Value": "{:.6f}".format(site_count / len(patterns))},
        {"Metric": "Determinability_rows_scanned", "Value": det_scanned},
        {"Metric": "Hard_conflicts", "Value": hard_conflicts},
        {"Metric": "Partial_present_P_cells", "Value": partial_present},
        {"Metric": "Fully_missing_cells", "Value": fully_missing},
        {"Metric": "Sites_without_observed_present", "Value": sites_without_present},
        {"Metric": "Patterns_guaranteeing_non_A", "Value": sum(
            1 for row in pattern_rows if row["Ascertainment_non_A_guaranteed"] == "YES")},
        {"Metric": "Sites_guaranteeing_non_A", "Value": guaranteed_patterns},
        {"Metric": "Testing_max_sites", "Value": args.max_sites if args.max_sites else "NONE"},
        {"Metric": "State_order", "Value": "A,S,34,M,73,L"},
        {"Metric": "Ascertainment_condition", "Value": "not all {} tips are A".format(len(species))},
    ]
    write_tsv(args.out_prefix + "_run_qc.tsv", ["Metric", "Value"], qc_rows)
    write_tsv(args.out_prefix + "_analysis_parameters.tsv", ["Parameter", "Value"], [
        {"Parameter": "Fine_states", "Value": "A,S,34,M,73,L"},
        {"Parameter": "Partial_present_P", "Value": "S|34|M|73|L"},
        {"Parameter": "Full_missing_question_mark", "Value": "A|S|34|M|73|L"},
        {"Parameter": "Peak34_window", "Value": "30-39"},
        {"Parameter": "Peak73_window", "Value": "68-78"},
        {"Parameter": "Ascertainment_condition", "Value": "at least one extant tip has a non-A intron state"},
    ])
    print("PASS: {:,} sites compressed into {:,} fine-state patterns; P cells={:,}, ? cells={:,}.".format(
        site_count, len(patterns), partial_present, fully_missing), flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write("ERROR: {}\n".format(exc))
        sys.exit(1)
