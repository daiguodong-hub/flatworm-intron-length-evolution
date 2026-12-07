#!/usr/bin/env python3
"""Combine MAIN/ALL_STRICT and free/fixed branch ASR summaries."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


METRICS = (
    "Parent_P_absent", "Parent_P_present", "Parent_P34_given_present",
    "Parent_P73_given_present", "Parent_POTHER_given_present",
    "Child_P_absent", "Child_P_present", "Child_P34_given_present",
    "Child_P73_given_present", "Child_POTHER_given_present",
)


def read_tsv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main-comparison", type=Path, required=True)
    ap.add_argument("--strict-comparison", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--prefix", default="All_50_species_fourway_asr")
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    long_rows = []
    for site_set, path in (("MAIN", args.main_comparison), ("ALL_STRICT", args.strict_comparison)):
        for row in read_tsv(path):
            for branch_mode in ("FREE", "FIXED"):
                out = {
                    "Site_set": site_set,
                    "Branch_mode": branch_mode,
                    "Analysis": f"{site_set}_{branch_mode}",
                    "Overlap_class": row["Overlap_class"],
                    "Target_lineage": row["Target_lineage"],
                    "Target_state": row["Target_state"],
                    "Sites": row["Sites"],
                }
                prefix = branch_mode.capitalize()
                for metric in METRICS:
                    out[metric] = row[f"{prefix}_{metric}"]
                long_rows.append(out)

    fields = ["Site_set", "Branch_mode", "Analysis", "Overlap_class", "Target_lineage",
              "Target_state", "Sites", *METRICS]
    write_tsv(args.output_dir / f"{args.prefix}_posterior_long.tsv", fields, long_rows)

    aggregate = [r for r in long_rows if r["Overlap_class"] == "ALL_TARGET_CLASSES"]
    groups = defaultdict(list)
    for row in aggregate:
        groups[(row["Target_lineage"], row["Target_state"])].append(row)
    robustness = []
    for (lineage, target), rows in sorted(groups.items()):
        if len(rows) != 4:
            raise RuntimeError(f"Expected four analyses for {lineage}/{target}; found {len(rows)}")
        dominant = []
        for row in rows:
            length_probs = {
                "P34": float(row["Parent_P34_given_present"]),
                "P73": float(row["Parent_P73_given_present"]),
                "OTHER": float(row["Parent_POTHER_given_present"]),
            }
            dominant.append(max(length_probs, key=length_probs.get))
        target_metric = f"Child_{target}_given_present"
        record = {
            "Target_lineage": lineage,
            "Target_state": target,
            "Analyses": 4,
            "Parent_dominant_states": ",".join(dominant),
            "Parent_dominant_state_consistent": "YES" if len(set(dominant)) == 1 else "NO",
            "Parent_dominant_state": dominant[0] if len(set(dominant)) == 1 else "MIXED",
        }
        for metric in ("Parent_P_absent", "Parent_P_present", "Parent_P34_given_present",
                       "Parent_P73_given_present", "Parent_POTHER_given_present"):
            vals = [float(r[metric]) for r in rows]
            record[f"Min_{metric}"] = f"{min(vals):.6f}"
            record[f"Max_{metric}"] = f"{max(vals):.6f}"
        target_vals = [float(r[target_metric]) for r in rows]
        record["Min_Child_target_probability_given_present"] = f"{min(target_vals):.6f}"
        record["Max_Child_target_probability_given_present"] = f"{max(target_vals):.6f}"
        robustness.append(record)
    robust_fields = list(robustness[0])
    write_tsv(args.output_dir / f"{args.prefix}_robustness_summary.tsv", robust_fields, robustness)
    write_tsv(
        args.output_dir / f"{args.prefix}_run_qc.tsv",
        ["Analysis_combinations", "Aggregate_targets", "Status"],
        [{"Analysis_combinations": 4, "Aggregate_targets": len(groups), "Status": "PASS"}],
    )


if __name__ == "__main__":
    main()
