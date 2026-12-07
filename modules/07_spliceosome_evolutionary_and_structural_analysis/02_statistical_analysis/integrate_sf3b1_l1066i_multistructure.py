#!/usr/bin/env python3
"""Integrate SF3B1 L1066I multi-rotamer effects across structures."""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path


SHARED_METRICS = {
    "Distance_to_R1074_A", "Distance_to_PHF5A_A", "Distance_to_SF3B3_A"
}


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


def numeric(value):
    try:
        number = float(value)
        return number if math.isfinite(number) else None
    except (TypeError, ValueError):
        return None


def direction(delta):
    if delta is None or abs(delta) < 1e-12:
        return "ZERO_OR_NA"
    return "INCREASE" if delta > 0 else "DECREASE"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", nargs=2, action="append", metavar=("PDB_ID", "TSV"), required=True)
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()

    if len(args.summary) < 2:
        raise ValueError("At least two structure summaries are required")
    structure_rows = []
    seen = set()
    for pdb_id, path in args.summary:
        if pdb_id in seen:
            raise ValueError(f"Duplicate PDB ID: {pdb_id}")
        seen.add(pdb_id)
        rows = read_tsv(path)
        required = {"Metric", "Paired_rotamers", "Delta_median", "Delta_min", "Delta_max",
                    "Positive_delta_fraction", "Negative_delta_fraction",
                    "Direction_consistent_ge80pct"}
        if not rows or not required.issubset(rows[0]):
            raise ValueError(f"Invalid robustness summary: {path}")
        for row in rows:
            structure_rows.append({"PDB_ID":pdb_id, **row})

    by_metric = defaultdict(list)
    for row in structure_rows:
        by_metric[row["Metric"]].append(row)

    consensus = []
    for metric in sorted(by_metric):
        rows = by_metric[metric]
        available = [r for r in rows if numeric(r["Delta_median"]) is not None]
        robust = [r for r in available if r["Direction_consistent_ge80pct"] == "YES"]
        increase = [r for r in robust if direction(numeric(r["Delta_median"])) == "INCREASE"]
        decrease = [r for r in robust if direction(numeric(r["Delta_median"])) == "DECREASE"]
        if metric not in SHARED_METRICS:
            status = "SINGLE_CONTEXT_METRIC"
        elif len(increase) >= 2 or len(decrease) >= 2:
            status = "SUPPORTED_SAME_DIRECTION_IN_AT_LEAST_2_STRUCTURES"
        elif increase and decrease:
            status = "CONFLICTING_ROBUST_DIRECTIONS"
        elif not robust:
            status = "NO_WITHIN_STRUCTURE_ROBUST_EFFECT"
        else:
            status = "ONE_STRUCTURE_ONLY_ROBUST_EFFECT"
        consensus.append({
            "Metric":metric,
            "Structures_total":len(rows),
            "Structures_with_available_metric":len(available),
            "Structures_with_robust_effect":len(robust),
            "Robust_increase_structures":";".join(r["PDB_ID"] for r in increase) or "NONE",
            "Robust_decrease_structures":";".join(r["PDB_ID"] for r in decrease) or "NONE",
            "Cross_structure_status":status,
        })

    shared_supported = [r for r in consensus if r["Metric"] in SHARED_METRICS and
                        r["Cross_structure_status"].startswith("SUPPORTED_")]
    stop_go = "CONTINUE_FUNCTIONAL_FOLLOWUP" if shared_supported else "STOP_DEEP_L1066I_MODELLING"
    failures = []
    expected_ids = {"7Q4O", "5ZYA", "5IFE"}
    if seen != expected_ids:
        failures.append("EXPECTED_THREE_STRUCTURES_NOT_COMPLETE")
    if any(int(r["Paired_rotamers"]) < 9 for r in structure_rows
           if numeric(r["Delta_median"]) is not None):
        failures.append("INCOMPLETE_PAIRED_ROTAMERS")
    run_status = "PASS" if not failures else "REVIEW_REQUIRED"

    prefix = args.out_prefix
    structure_fields = ["PDB_ID", "Metric", "Paired_rotamers", "WT_median", "MUT_median",
                        "Delta_median", "Delta_min", "Delta_max", "Positive_delta_fraction",
                        "Negative_delta_fraction", "Direction_consistent_ge80pct"]
    write_tsv(prefix+"_structure_effects.tsv", structure_rows, structure_fields)
    write_tsv(prefix+"_cross_structure_consensus.tsv", consensus,
              ["Metric", "Structures_total", "Structures_with_available_metric",
               "Structures_with_robust_effect", "Robust_increase_structures",
               "Robust_decrease_structures", "Cross_structure_status"])
    qc = [
        {"Metric":"Run_status", "Value":run_status},
        {"Metric":"QC_failures", "Value":";".join(failures) if failures else "NONE"},
        {"Metric":"Structures_integrated", "Value":len(seen)},
        {"Metric":"Structure_IDs", "Value":";".join(sorted(seen))},
        {"Metric":"Shared_metrics_with_cross_structure_support", "Value":len(shared_supported)},
        {"Metric":"Stop_go_decision", "Value":stop_go},
        {"Metric":"Interpretation", "Value":"geometry_sensitivity_screen_not_causality"},
    ]
    write_tsv(prefix+"_run_qc.tsv", qc, ["Metric", "Value"])
    for row in qc:
        print(f"{row['Metric']}\t{row['Value']}")
    if failures:
        raise RuntimeError("Multi-structure integration requires review: "+";".join(failures))


if __name__ == "__main__":
    main()
