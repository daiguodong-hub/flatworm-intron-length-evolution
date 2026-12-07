#!/usr/bin/env python3
"""Prepare directional robust terms for peak-window interpretation.

All robust enriched terms are retained in their original direction.  For the
direct Cestoda W73-only versus W34-only comparison, robust depleted terms are
also inverted to create an explicit W34-only versus W73-only enrichment table.
This makes the biologically symmetric comparison available to the downstream
GO-slim and pathway-name reduction without treating heterogeneous background
depletion in the other tests as a foreground enrichment result.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter
from pathlib import Path


DIRECT_TEST = "CEST_W73_ONLY_VS_W34_ONLY"
REVERSE_TEST = "CEST_W34_ONLY_VS_W73_ONLY"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--robust-terms", required=True)
    p.add_argument("--robust-enriched", required=True)
    p.add_argument("--output-prefix", required=True)
    return p.parse_args()


def read_tsv(path):
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        fields = list(reader.fieldnames or [])
        return fields, [dict(row) for row in reader]


def write_tsv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as h:
        writer = csv.DictWriter(h, fieldnames=fields, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    value = str(value).strip()
    if value == "Inf":
        return math.inf
    if value == "-Inf":
        return -math.inf
    if value in {"", "NA", "NaN", "nan", ".", "-"}:
        return math.nan
    return float(value)


def fmt(value):
    if value == math.inf:
        return "Inf"
    if value == -math.inf:
        return "-Inf"
    if not math.isfinite(value):
        return "NA"
    return f"{value:.10g}"


def reciprocal(value):
    x = number(value)
    if not math.isfinite(x):
        return 0.0 if x == math.inf else math.nan
    if x == 0:
        return math.inf
    return 1.0 / x


def invert_direct(row):
    out = dict(row)
    out["Peak_test"] = REVERSE_TEST
    out["Effect_direction"] = "ENRICHED"
    out["MH_Common_OR"] = fmt(reciprocal(row["MH_Common_OR"]))
    out["MH_Log2_OR"] = fmt(-number(row["MH_Log2_OR"]))
    old_low = row["MH_OR_CI95_low"]
    old_high = row["MH_OR_CI95_high"]
    out["MH_OR_CI95_low"] = fmt(reciprocal(old_high))
    out["MH_OR_CI95_high"] = fmt(reciprocal(old_low))
    swap_pairs = (
        ("Target_universe_total_n", "Control_universe_total_n"),
        ("Target_total_hits", "Control_total_hits"),
        ("Target_pooled_fraction_descriptive", "Control_pooled_fraction_descriptive"),
        ("Species_enriched_direction_n", "Species_depleted_direction_n"),
    )
    for left, right in swap_pairs:
        out[left], out[right] = row[right], row[left]
    if "LOO_min_MH_OR" in row and "LOO_max_MH_OR" in row:
        out["LOO_min_MH_OR"] = fmt(reciprocal(row["LOO_max_MH_OR"]))
        out["LOO_max_MH_OR"] = fmt(reciprocal(row["LOO_min_MH_OR"]))
    out["Original_peak_test"] = DIRECT_TEST
    out["Original_effect_direction"] = "DEPLETED"
    out["Interpretation_direction"] = "W34_ONLY_OVER_W73_ONLY"
    return out


def main():
    a = parse_args()
    prefix = Path(a.output_prefix).expanduser().resolve()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    robust_fields, robust = read_tsv(a.robust_terms)
    enriched_fields, enriched = read_tsv(a.robust_enriched)
    required = {"Peak_test", "Database", "Term", "Effect_direction",
                "MH_Common_OR", "MH_Log2_OR", "MH_OR_CI95_low",
                "MH_OR_CI95_high"}
    missing = required - set(robust_fields)
    if missing:
        raise ValueError(f"Robust-term table missing columns: {sorted(missing)}")
    if robust_fields != enriched_fields:
        raise ValueError("Robust and robust-enriched column orders differ")

    print("[1/3] Validating robust enriched subset", flush=True)
    robust_enriched_keys = {
        (r["Peak_test"], r["Database"], r["Term"])
        for r in robust if r["Effect_direction"] == "ENRICHED"
    }
    input_enriched_keys = {
        (r["Peak_test"], r["Database"], r["Term"]) for r in enriched
    }
    missing_enriched = robust_enriched_keys - input_enriched_keys
    foreign_enriched = input_enriched_keys - robust_enriched_keys

    print("[2/3] Inverting direct-comparison depleted terms", flush=True)
    output = []
    for row in enriched:
        out = dict(row)
        out["Original_peak_test"] = row["Peak_test"]
        out["Original_effect_direction"] = row["Effect_direction"]
        out["Interpretation_direction"] = (
            "W73_ONLY_OVER_W34_ONLY" if row["Peak_test"] == DIRECT_TEST
            else "WINDOW_OVER_WITHIN_LINEAGE_BACKGROUND"
        )
        output.append(out)
    reverse_rows = []
    for row in robust:
        if row["Peak_test"] == DIRECT_TEST and row["Effect_direction"] == "DEPLETED":
            reverse_rows.append(invert_direct(row))
    output.extend(reverse_rows)

    duplicate_keys = Counter(
        (r["Peak_test"], r["Database"], r["Term"]) for r in output
    )
    duplicates = [key for key, n in duplicate_keys.items() if n > 1]
    output.sort(key=lambda r: (r["Peak_test"], r["Database"], r["Term"]))

    print("[3/3] Writing directional interpretation input and QC", flush=True)
    extra = ["Original_peak_test", "Original_effect_direction", "Interpretation_direction"]
    fields = robust_fields + [x for x in extra if x not in robust_fields]
    write_tsv(str(prefix) + "_directional_robust_enriched_terms.tsv", fields, output)
    summary = Counter((r["Peak_test"], r["Database"]) for r in output)
    summary_rows = [
        {"Peak_test": peak, "Database": database, "Robust_enriched_terms_n": n}
        for (peak, database), n in sorted(summary.items())
    ]
    write_tsv(str(prefix) + "_directional_counts.tsv",
              ["Peak_test", "Database", "Robust_enriched_terms_n"], summary_rows)
    conflicts = []
    for key in sorted(missing_enriched):
        conflicts.append({"Item": "|".join(key), "Reason": "MISSING_FROM_ENRICHED_INPUT"})
    for key in sorted(foreign_enriched):
        conflicts.append({"Item": "|".join(key), "Reason": "FOREIGN_ENRICHED_INPUT"})
    for key in sorted(duplicates):
        conflicts.append({"Item": "|".join(key), "Reason": "DUPLICATE_OUTPUT_KEY"})
    write_tsv(str(prefix) + "_conflicts.tsv", ["Item", "Reason"], conflicts)
    status = "PASS" if not conflicts and reverse_rows else "REVIEW_REQUIRED"
    qc = [
        {"Metric": "Input_robust_terms", "Value": len(robust)},
        {"Metric": "Input_robust_enriched_terms", "Value": len(enriched)},
        {"Metric": "Direct_W73_over_W34_enriched_terms", "Value": sum(r["Peak_test"] == DIRECT_TEST for r in enriched)},
        {"Metric": "Reverse_W34_over_W73_terms_created", "Value": len(reverse_rows)},
        {"Metric": "Directional_output_rows", "Value": len(output)},
        {"Metric": "Conflict_rows", "Value": len(conflicts)},
        {"Metric": "Status", "Value": status},
    ]
    write_tsv(str(prefix) + "_run_qc.tsv", ["Metric", "Value"], qc)
    for row in qc:
        print(f"{row['Metric']}\t{row['Value']}")
    if status != "PASS":
        raise RuntimeError("Directional function input preparation requires review")


if __name__ == "__main__":
    main()
