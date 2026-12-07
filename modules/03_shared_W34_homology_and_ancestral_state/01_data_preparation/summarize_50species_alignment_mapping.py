#!/usr/bin/env python3
"""Stream and summarize the 50-species intron-to-alignment mapping table."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


EXPECTED_SPECIES = 50
EXPECTED_ROWS = 4_693_000
FATAL_STATUSES = {"MULTIPLE_ALIGNMENT_HITS", "INVALID_AA_POSITION"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mapping", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--prefix", default="All_50_species_intron_alignment_position")
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    overall = Counter()
    by_species = defaultdict(Counter)
    species_rows = Counter()
    aa_usable = Counter()
    ogs = defaultdict(set)

    with args.mapping.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"Species", "AA_map_status", "Alignment_map_status", "Orthogroup"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Missing columns: {sorted(missing)}")
        for n, row in enumerate(reader, start=1):
            sp = row["Species"].strip()
            aa_status = row["AA_map_status"].strip()
            status = row["Alignment_map_status"].strip()
            species_rows[sp] += 1
            overall[status] += 1
            by_species[sp][status] += 1
            if aa_status.startswith("OK"):
                aa_usable[sp] += 1
            if status == "OK" and row["Orthogroup"] not in ("", "NA", "."):
                ogs[sp].add(row["Orthogroup"])
            if n % 1_000_000 == 0:
                print(f"[INFO] {n:,} rows summarized", flush=True)

    total = sum(species_rows.values())
    all_statuses = sorted(overall)
    status_path = args.outdir / f"{args.prefix}_status_counts.tsv"
    with status_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Alignment_map_status", "Rows", "Fraction"])
        for status in all_statuses:
            w.writerow([status, overall[status], f"{overall[status] / total:.8f}"])

    species_path = args.outdir / f"{args.prefix}_species_qc.tsv"
    failed_species = 0
    warned_species = 0
    with species_path.open("w", encoding="utf-8", newline="") as fh:
        fields = [
            "Species", "Total_rows", "AA_mappable_rows", "Alignment_OK",
            "Alignment_OK_fraction_of_AA_mappable", "Mapped_orthogroups",
            *all_statuses, "Status",
        ]
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for sp in sorted(species_rows):
            ok = by_species[sp]["OK"]
            denom = aa_usable[sp]
            rate = ok / denom if denom else 0.0
            fatal_n = sum(by_species[sp][x] for x in FATAL_STATUSES)
            out_of_range_fraction = by_species[sp]["AA_POSITION_OUT_OF_RANGE"] / denom if denom else 0.0
            if denom == 0 or ok == 0 or fatal_n or rate < 0.50:
                status = "FAIL"
                failed_species += 1
            elif out_of_range_fraction > 0.15:
                status = "WARN"
                warned_species += 1
            else:
                status = "PASS"
            rec = {
                "Species": sp,
                "Total_rows": species_rows[sp],
                "AA_mappable_rows": denom,
                "Alignment_OK": ok,
                "Alignment_OK_fraction_of_AA_mappable": f"{rate:.8f}",
                "Mapped_orthogroups": len(ogs[sp]),
                "Status": status,
            }
            rec.update({x: by_species[sp][x] for x in all_statuses})
            w.writerow(rec)

    fatal_total = sum(overall[x] for x in FATAL_STATUSES)
    species_n = len(species_rows)
    run_status = "PASS"
    if total != EXPECTED_ROWS or species_n != EXPECTED_SPECIES or failed_species or fatal_total:
        run_status = "FAIL"
    elif warned_species:
        run_status = "REVIEW_REQUIRED"

    run_path = args.outdir / f"{args.prefix}_run_qc.tsv"
    with run_path.open("w", encoding="utf-8") as fh:
        fh.write("Metric\tValue\n")
        fh.write(f"Expected_rows\t{EXPECTED_ROWS}\n")
        fh.write(f"Observed_rows\t{total}\n")
        fh.write(f"Expected_species\t{EXPECTED_SPECIES}\n")
        fh.write(f"Observed_species\t{species_n}\n")
        fh.write(f"AA_mappable_rows\t{sum(aa_usable.values())}\n")
        fh.write(f"Alignment_OK_rows\t{overall['OK']}\n")
        fh.write(f"Alignment_OK_fraction_of_AA_mappable\t{overall['OK'] / max(1, sum(aa_usable.values())):.8f}\n")
        fh.write(f"Fatal_mapping_errors\t{fatal_total}\n")
        fh.write(f"AA_position_out_of_range_rows\t{overall['AA_POSITION_OUT_OF_RANGE']}\n")
        fh.write(f"PASS_species\t{species_n - failed_species - warned_species}\n")
        fh.write(f"WARN_species\t{warned_species}\n")
        fh.write(f"FAIL_species\t{failed_species}\n")
        fh.write(f"Run_status\t{run_status}\n")

    print(f"Rows={total:,}; species={species_n}; mapped={overall['OK']:,}; status={run_status}", flush=True)


if __name__ == "__main__":
    main()
