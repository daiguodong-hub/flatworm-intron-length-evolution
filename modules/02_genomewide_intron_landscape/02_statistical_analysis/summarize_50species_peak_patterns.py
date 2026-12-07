#!/usr/bin/env python3
"""QC the 50-species focal peak-pattern classification outputs."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


EXPECTED_SITES = 1_882_301
EXPECTED_GROUPS = {
    "Cestoda": 19,
    "Trematoda": 11,
    "Rhabditophora": 4,
    "Macrostomorpha": 2,
    "Monogenea": 1,
    "Annelida": 1,
    "Nematoda": 11,
    "Vertebrata": 1,
}


def read_parameters(path: Path) -> dict[str, str]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return {
            row["Parameter"]: row["Value"]
            for row in csv.DictReader(handle, delimiter="\t")
        }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prefix", required=True, type=Path)
    args = parser.parse_args()
    prefix = str(args.prefix)
    counts_path = Path(prefix + "_pattern_counts.tsv")
    params_path = Path(prefix + "_analysis_parameters.tsv")
    candidates_path = Path(prefix + "_core_candidate_sites.tsv")

    pattern_counts: dict[str, int] = {}
    with counts_path.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            pattern_counts[row["Pattern_class"]] = int(row["Site_count"])
    total = sum(pattern_counts.values())
    expected_candidates = total - pattern_counts.get("OTHER_OR_UNRESOLVED", 0)

    candidate_rows = 0
    with candidates_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        for candidate_rows, _ in enumerate(reader, start=1):
            pass

    parameters = read_parameters(params_path)
    failures: list[str] = []
    if total != EXPECTED_SITES:
        failures.append("site_count")
    if candidate_rows != expected_candidates:
        failures.append("candidate_count")
    if pattern_counts.get("GROUP_MISSING", 0):
        failures.append("required_group_missing")
    if parameters.get("Peak34_window") != "30-39":
        failures.append("peak34_window")
    if parameters.get("Peak73_window") != "68-78":
        failures.append("peak73_window")
    for group, expected in EXPECTED_GROUPS.items():
        if int(parameters.get(f"Species_count_{group}", -1)) != expected:
            failures.append(f"species_count_{group}")

    qc_path = Path(prefix + "_peak_pattern_run_qc.tsv")
    with qc_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Metric", "Value"])
        writer.writerows([
            ("Expected_sites", EXPECTED_SITES),
            ("Observed_sites", total),
            ("Candidate_sites", candidate_rows),
            ("Other_or_unresolved_sites", pattern_counts.get("OTHER_OR_UNRESOLVED", 0)),
            ("Pattern_classes", len(pattern_counts)),
            ("Group_missing_sites", pattern_counts.get("GROUP_MISSING", 0)),
            ("Peak34_window", parameters.get("Peak34_window", "NA")),
            ("Peak73_window", parameters.get("Peak73_window", "NA")),
            ("Failure_reasons", ";".join(failures) if failures else "NONE"),
            ("Run_status", "FAIL" if failures else "PASS"),
        ])
    print(f"Sites={total:,}; candidates={candidate_rows:,}; "
          f"status={'FAIL' if failures else 'PASS'}")


if __name__ == "__main__":
    main()
