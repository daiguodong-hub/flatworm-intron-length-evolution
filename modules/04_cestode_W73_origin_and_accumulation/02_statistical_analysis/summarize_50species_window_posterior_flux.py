#!/usr/bin/env python3
"""Reconcile and compare four opportunity-weighted posterior CTMC entry maps.

Comparisons use ALL_SITES, the same homologous-site universe in every cell.
Entry counts are normalized by represented sites and focal total branch length.
Observed-destination-only scopes are not compared across lineages.
"""

from __future__ import annotations

import argparse
import csv
import math
import os


STATES = ("A", "S", "34", "M", "73", "L")
CELLS = (("CESTODA", "34"), ("CESTODA", "73"),
         ("TREMATODA", "34"), ("TREMATODA", "73"))


def read_tsv(path, required):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or ())
        if missing:
            raise RuntimeError(f"Missing columns in {path}: {','.join(sorted(missing))}")
        return list(reader)


def finite_nonnegative(value, label):
    try:
        x = float(value)
    except (TypeError, ValueError) as exc:
        raise RuntimeError(f"Invalid number for {label}: {value}") from exc
    if not math.isfinite(x) or x < 0:
        raise RuntimeError(f"Negative or nonfinite value for {label}: {value}")
    return x


def read_cell(prefix, regime, destination):
    qc_rows = read_tsv(prefix + "_run_qc.tsv", ["Metric", "Value"])
    qc = {}
    for row in qc_rows:
        if row["Metric"] in qc:
            raise RuntimeError(f"Duplicate QC metric in {prefix}: {row['Metric']}")
        qc[row["Metric"]] = row["Value"]
    for key, expected in (("Run_status", "PASS"), ("Model", "F3"),
                          ("Target_regime", regime), ("Destination_state", destination)):
        if qc.get(key) != expected:
            raise RuntimeError(f"QC mismatch for {prefix}: {key}={qc.get(key)}; expected {expected}")
    pattern_n = int(qc["Patterns_used"])
    site_n = int(qc["Sites_represented"])
    length = finite_nonnegative(qc["Target_total_branch_length"], prefix)
    qc_event_total = finite_nonnegative(qc["Posterior_expected_events_into_destination"], prefix)
    if pattern_n <= 0 or site_n <= 0 or length <= 0:
        raise RuntimeError(f"Empty pattern/site/branch exposure in {prefix}")

    rows = read_tsv(prefix + "_source_summary.tsv", [
        "Scope", "Source_state", "Destination_state", "Sites_in_scope",
        "Posterior_expected_events", "Posterior_expected_dwell_time",
    ])
    selected = [row for row in rows if row["Scope"] == "ALL_SITES"]
    expected_sources = set(STATES) - {destination}
    if len(selected) != 5 or {r["Source_state"] for r in selected} != expected_sources:
        raise RuntimeError(f"Incomplete or duplicate ALL_SITES source rows in {prefix}")
    for row in selected:
        if row["Destination_state"] != destination or int(row["Sites_in_scope"]) != site_n:
            raise RuntimeError(f"Source/QC destination or site mismatch in {prefix}")
    events = {row["Source_state"]: finite_nonnegative(row["Posterior_expected_events"], prefix)
              for row in selected}
    dwell = {row["Source_state"]: finite_nonnegative(row["Posterior_expected_dwell_time"], prefix)
             for row in selected}
    total = sum(events.values())
    if total <= 0 or abs(total - qc_event_total) > max(1e-6, qc_event_total * 1e-9):
        raise RuntimeError(f"ALL_SITES source-event total does not reconcile with QC: {prefix}")
    return {"Prefix": prefix, "Regime": regime, "Destination": destination,
            "Patterns": pattern_n, "Sites": site_n, "Branch_length": length,
            "Events": events, "Dwell": dwell, "Total_events": total,
            "Input_identity": {key: qc[key] for key in (
                "Parameter_estimates_file", "Patterns_file", "Tip_order_file",
                "Branch_regimes_file", "Tree_scale")}}


def build_results(cells):
    pattern_set = {x["Patterns"] for x in cells.values()}
    site_set = {x["Sites"] for x in cells.values()}
    if len(pattern_set) != 1 or len(site_set) != 1:
        raise RuntimeError("Four maps must represent identical pattern and site universes")
    identities = [x["Input_identity"] for x in cells.values()]
    if any(x != identities[0] for x in identities[1:]):
        raise RuntimeError("Four maps do not use identical model, patterns, tree or scaling")
    for regime in ("CESTODA", "TREMATODA"):
        a, b = cells[(regime, "34")], cells[(regime, "73")]
        if abs(a["Branch_length"] - b["Branch_length"]) > max(1e-9, a["Branch_length"] * 1e-9):
            raise RuntimeError(f"Branch exposure differs between 34/73 runs for {regime}")
    route_rows, summary_rows = [], []
    by_cell = {}
    for regime, dest in CELLS:
        x = cells[(regime, dest)]
        exposure = x["Sites"] * x["Branch_length"]
        total = x["Total_events"]
        gain = x["Events"]["A"]
        remodel = total - gain
        summary = {
            "Regime": regime, "Destination_state": dest,
            "Window_bp": "30-39" if dest == "34" else "68-78",
            "Patterns": x["Patterns"], "Sites": x["Sites"],
            "Total_target_branch_length": x["Branch_length"],
            "Posterior_expected_entries": total,
            "Entries_per_site_per_total_branch_length": total / exposure,
            "Absent_source_entry_fraction": gain / total,
            "Present_source_remodeling_fraction": remodel / total,
            "Inference_limit": "POSTERIOR_EXPECTATION_UNDER_F3",
        }
        summary_rows.append(summary)
        by_cell[(regime, dest)] = summary
        for source in STATES:
            if source == dest:
                continue
            route_rows.append({
                "Regime": regime, "Source_state": source,
                "Destination_state": dest,
                "Route_class": "INTRON_GAIN" if source == "A" else "LENGTH_REMODELING",
                "Posterior_expected_entries": x["Events"][source],
                "Fraction_of_all_entries": x["Events"][source] / total,
                "Entries_per_site_per_total_branch_length": x["Events"][source] / exposure,
                "Posterior_source_dwell_fraction": x["Dwell"][source] / exposure,
                "Source_opportunity_accounted_for": "YES_POSTERIOR_MAPPING",
            })
    contrasts = []
    for dest in ("34", "73"):
        c = by_cell[("CESTODA", dest)]
        t = by_cell[("TREMATODA", dest)]
        contrasts.append({
            "Contrast": "CESTODA_MINUS_TREMATODA",
            "Destination_state": dest,
            "First_flux": c["Entries_per_site_per_total_branch_length"],
            "Second_flux": t["Entries_per_site_per_total_branch_length"],
            "First_minus_second": c["Entries_per_site_per_total_branch_length"] - t["Entries_per_site_per_total_branch_length"],
            "First_divided_by_second": c["Entries_per_site_per_total_branch_length"] / t["Entries_per_site_per_total_branch_length"] if t["Entries_per_site_per_total_branch_length"] > 0 else "NA",
            "Uncertainty_status": "POINT_ESTIMATE_ONLY",
        })
    for regime in ("CESTODA", "TREMATODA"):
        a = by_cell[(regime, "73")]
        b = by_cell[(regime, "34")]
        contrasts.append({
            "Contrast": f"{regime}_73_MINUS_34",
            "Destination_state": "73_vs_34",
            "First_flux": a["Entries_per_site_per_total_branch_length"],
            "Second_flux": b["Entries_per_site_per_total_branch_length"],
            "First_minus_second": a["Entries_per_site_per_total_branch_length"] - b["Entries_per_site_per_total_branch_length"],
            "First_divided_by_second": a["Entries_per_site_per_total_branch_length"] / b["Entries_per_site_per_total_branch_length"] if b["Entries_per_site_per_total_branch_length"] > 0 else "NA",
            "Uncertainty_status": "POINT_ESTIMATE_ONLY",
        })
    return route_rows, summary_rows, contrasts


def write_tsv(path, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for regime, dest in CELLS:
        p.add_argument(f"--{regime.lower()}{dest}-prefix", required=True)
    p.add_argument("--out-prefix", required=True)
    args = p.parse_args()
    cells = {}
    for regime, dest in CELLS:
        prefix = getattr(args, f"{regime.lower()}{dest}_prefix")
        cells[(regime, dest)] = read_cell(prefix, regime, dest)
    routes, summaries, contrasts = build_results(cells)
    write_tsv(args.out_prefix + "_route_flux.tsv", routes)
    write_tsv(args.out_prefix + "_window_flux_summary.tsv", summaries)
    write_tsv(args.out_prefix + "_contrasts.tsv", contrasts)
    write_tsv(args.out_prefix + "_analysis_parameters.tsv", [
        {"Parameter": "Site_scope", "Value": "ALL_SITES; same site universe in all four cells"},
        {"Parameter": "Numerator", "Value": "posterior expected entries from source to destination on focal branches"},
        {"Parameter": "Normalization", "Value": "sites represented multiplied by total focal branch length"},
        {"Parameter": "Opportunity", "Value": "source-state opportunity integrated in the CTMC posterior jump kernel"},
        {"Parameter": "Dwell_note", "Value": "posterior dwell is diagnostic; never multiply it by raw q after tip conditioning"},
        {"Parameter": "Interpretation_limit", "Value": "event flux is not a mutation rate, fitness effect, or exclusive origin attribution"},
        {"Parameter": "Uncertainty_limit", "Value": "requires site/block bootstrap and alternative-model sensitivity"},
    ])
    write_tsv(args.out_prefix + "_run_qc.tsv", [
        {"Metric": "Input_cells", "Value": len(cells)},
        {"Metric": "Patterns_per_cell", "Value": summaries[0]["Patterns"]},
        {"Metric": "Sites_per_cell", "Value": summaries[0]["Sites"]},
        {"Metric": "Route_rows", "Value": len(routes)},
        {"Metric": "Window_summary_rows", "Value": len(summaries)},
        {"Metric": "Contrast_rows", "Value": len(contrasts)},
        {"Metric": "Run_status", "Value": "PASS"},
    ])
    print("PASS: four-cell opportunity-weighted posterior-flux summary complete")


if __name__ == "__main__":
    main()
