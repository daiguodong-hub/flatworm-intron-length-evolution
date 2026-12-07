#!/usr/bin/env python3
"""Compare free-branch and fixed-relative-branch ASR classifications."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from summarize_50species_joint_asr_origins import KEY_NODES, joint_call, read_state, stem_event, write_tsv


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def count_rows(counter, key_names):
    totals = defaultdict(int)
    for key, count in counter.items():
        totals[key[:-1]] += count
    out = []
    for key, count in sorted(counter.items()):
        total = totals[key[:-1]]
        row = dict(zip(key_names, key))
        row.update({"Count": count, "Total": total, "Percent": f"{100 * count / total:.4f}"})
        out.append(row)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--free-site-classifications", type=Path, required=True)
    ap.add_argument("--baseline-dataset", default="MAIN")
    ap.add_argument("--fixed-presence", type=Path, required=True)
    ap.add_argument("--fixed-length", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--prefix", default="All_50_species_main_free_fixed")
    ap.add_argument("--threshold", type=float, default=0.70)
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    baseline = [r for r in read_tsv(args.free_site_classifications)
                if r["Dataset"] == args.baseline_dataset]
    if not baseline:
        raise RuntimeError(f"No Dataset={args.baseline_dataset} rows found in free site classifications")
    nodes = set(KEY_NODES)
    pres = read_state(args.fixed_presence, nodes, False)
    leng = read_state(args.fixed_length, nodes, True)
    sites = sorted({int(r["Site_number"]) for r in baseline})
    expected = len(sites) * len(nodes)
    if sites != list(range(1, len(sites) + 1)):
        raise RuntimeError(f"{args.baseline_dataset} site numbers are not continuous")
    if len(pres) != expected or len(leng) != expected:
        raise RuntimeError(f"Incomplete fixed states: expected {expected}; presence={len(pres)} length={len(leng)}")

    precursor = Counter()
    events = Counter()
    precursor_changes = Counter()
    event_changes = Counter()
    target_means = defaultdict(lambda: defaultdict(float))
    site_out = []
    for row in baseline:
        site = int(row["Site_number"])
        parent = "ANC_CESTODA_TREMATODA"
        child = row["Child_node"]
        fixed_parent = joint_call(pres[(parent, site)], leng[(parent, site)], args.threshold)
        fixed_child = joint_call(pres[(child, site)], leng[(child, site)], args.threshold)
        fixed_event = stem_event(fixed_parent, fixed_child, row["Target_state"])
        key = (row["Overlap_class"], row["Target_lineage"], row["Target_state"])
        for overlap in (row["Overlap_class"], "ALL_TARGET_CLASSES"):
            base = (overlap, row["Target_lineage"], row["Target_state"])
            precursor[base + (fixed_parent,)] += 1
            events[base + (fixed_event,)] += 1
        precursor_changes[key + (row["Parent_joint_call"], fixed_parent)] += 1
        event_changes[key + (row["Stem_event_call"], fixed_event)] += 1

        pp, pl = pres[(parent, site)], leng[(parent, site)]
        cp, cl = pres[(child, site)], leng[(child, site)]
        for overlap in (row["Overlap_class"], "ALL_TARGET_CLASSES"):
            a = target_means[(overlap, row["Target_lineage"], row["Target_state"])]
            a["n"] += 1
            for key, value in (
                ("free_parent_abs", row["Parent_P_absent"]),
                ("free_parent_pres", row["Parent_P_present"]),
                ("free_parent_p34", row["Parent_P34_given_present"]),
                ("free_parent_p73", row["Parent_P73_given_present"]),
                ("free_parent_other", row["Parent_POTHER_given_present"]),
                ("fixed_parent_abs", pp["p0"]), ("fixed_parent_pres", pp["p1"]),
                ("fixed_parent_p34", pl["p0"]), ("fixed_parent_p73", pl["p1"]),
                ("fixed_parent_other", pl["p2"]),
                ("free_child_abs", row["Child_P_absent"]),
                ("free_child_pres", row["Child_P_present"]),
                ("free_child_p34", row["Child_P34_given_present"]),
                ("free_child_p73", row["Child_P73_given_present"]),
                ("free_child_other", row["Child_POTHER_given_present"]),
                ("fixed_child_abs", cp["p0"]), ("fixed_child_pres", cp["p1"]),
                ("fixed_child_p34", cl["p0"]), ("fixed_child_p73", cl["p1"]),
                ("fixed_child_other", cl["p2"]),
            ):
                a[key] += float(value)
        site_out.append({
            "Site_number": site,
            "Homologous_site_ID": row["Homologous_site_ID"],
            "Overlap_class": row["Overlap_class"],
            "Target_lineage": row["Target_lineage"],
            "Target_state": row["Target_state"],
            "Free_parent_call": row["Parent_joint_call"],
            "Fixed_parent_call": fixed_parent,
            "Parent_call_agreement": "YES" if row["Parent_joint_call"] == fixed_parent else "NO",
            "Fixed_parent_P_absent": f"{pp['p0']:.5f}",
            "Fixed_parent_P_present": f"{pp['p1']:.5f}",
            "Fixed_parent_P34_given_present": f"{pl['p0']:.5f}",
            "Fixed_parent_P73_given_present": f"{pl['p1']:.5f}",
            "Fixed_parent_POTHER_given_present": f"{pl['p2']:.5f}",
            "Child_node": child,
            "Free_child_call": row["Child_joint_call"],
            "Fixed_child_call": fixed_child,
            "Child_call_agreement": "YES" if row["Child_joint_call"] == fixed_child else "NO",
            "Fixed_child_P_absent": f"{cp['p0']:.5f}",
            "Fixed_child_P_present": f"{cp['p1']:.5f}",
            "Fixed_child_P34_given_present": f"{cl['p0']:.5f}",
            "Fixed_child_P73_given_present": f"{cl['p1']:.5f}",
            "Fixed_child_POTHER_given_present": f"{cl['p2']:.5f}",
            "Free_stem_event": row["Stem_event_call"],
            "Fixed_stem_event": fixed_event,
            "Stem_event_agreement": "YES" if row["Stem_event_call"] == fixed_event else "NO",
        })

    # Mean fixed posteriors must use one record per homologous site, not one per target.
    unique_meta = {}
    for r in baseline:
        unique_meta.setdefault(int(r["Site_number"]), r["Overlap_class"])
    accs = defaultdict(lambda: {"n": 0, "pa": 0.0, "pp": 0.0, "p34": 0.0, "p73": 0.0, "po": 0.0})
    for site, overlap in unique_meta.items():
        for node in KEY_NODES:
            p, l = pres[(node, site)], leng[(node, site)]
            a = accs[(overlap, node)]
            a["n"] += 1; a["pa"] += p["p0"]; a["pp"] += p["p1"]
            a["p34"] += l["p0"]; a["p73"] += l["p1"]; a["po"] += l["p2"]
    mean_rows = []
    for (overlap, node), a in sorted(accs.items()):
        n = a["n"]
        mean_rows.append({
            "Dataset": f"{args.baseline_dataset}_FIXED", "Overlap_class": overlap, "Node": node, "Sites": n,
            "Mean_P_absent": f"{a['pa']/n:.6f}", "Mean_P_present": f"{a['pp']/n:.6f}",
            "Mean_P34_given_present": f"{a['p34']/n:.6f}",
            "Mean_P73_given_present": f"{a['p73']/n:.6f}",
            "Mean_POTHER_given_present": f"{a['po']/n:.6f}",
        })

    base = args.output_dir / args.prefix
    write_tsv(Path(f"{base}_site_comparison.tsv"), list(site_out[0]), site_out)
    write_tsv(Path(f"{base}_fixed_precursor_summary.tsv"),
              ["Overlap_class", "Target_lineage", "Target_state", "Precursor_state", "Count", "Total", "Percent"],
              count_rows(precursor, ["Overlap_class", "Target_lineage", "Target_state", "Precursor_state"]))
    write_tsv(Path(f"{base}_fixed_stem_event_summary.tsv"),
              ["Overlap_class", "Target_lineage", "Target_state", "Stem_event", "Count", "Total", "Percent"],
              count_rows(events, ["Overlap_class", "Target_lineage", "Target_state", "Stem_event"]))
    write_tsv(Path(f"{base}_precursor_change_matrix.tsv"),
              ["Overlap_class", "Target_lineage", "Target_state", "Free_precursor", "Fixed_precursor", "Count", "Total", "Percent"],
              count_rows(precursor_changes, ["Overlap_class", "Target_lineage", "Target_state", "Free_precursor", "Fixed_precursor"]))
    write_tsv(Path(f"{base}_stem_event_change_matrix.tsv"),
              ["Overlap_class", "Target_lineage", "Target_state", "Free_event", "Fixed_event", "Count", "Total", "Percent"],
              count_rows(event_changes, ["Overlap_class", "Target_lineage", "Target_state", "Free_event", "Fixed_event"]))
    write_tsv(Path(f"{base}_fixed_node_mean_posteriors.tsv"), list(mean_rows[0]), mean_rows)
    target_mean_rows = []
    metric_names = (
        "free_parent_abs", "free_parent_pres", "free_parent_p34", "free_parent_p73", "free_parent_other",
        "fixed_parent_abs", "fixed_parent_pres", "fixed_parent_p34", "fixed_parent_p73", "fixed_parent_other",
        "free_child_abs", "free_child_pres", "free_child_p34", "free_child_p73", "free_child_other",
        "fixed_child_abs", "fixed_child_pres", "fixed_child_p34", "fixed_child_p73", "fixed_child_other",
    )
    pretty = {
        "abs": "P_absent", "pres": "P_present", "p34": "P34_given_present",
        "p73": "P73_given_present", "other": "POTHER_given_present"
    }
    for (overlap, lineage, target), a in sorted(target_means.items()):
        n = int(a["n"])
        out = {"Overlap_class": overlap, "Target_lineage": lineage, "Target_state": target, "Sites": n}
        for metric in metric_names:
            scope, node_role, measure = metric.split("_", 2)
            out[f"{scope.capitalize()}_{node_role.capitalize()}_{pretty[measure]}"] = f"{a[metric]/n:.6f}"
        target_mean_rows.append(out)
    write_tsv(Path(f"{base}_posterior_mean_comparison.tsv"), list(target_mean_rows[0]), target_mean_rows)
    agreement_parent = sum(r["Parent_call_agreement"] == "YES" for r in site_out)
    agreement_child = sum(r["Child_call_agreement"] == "YES" for r in site_out)
    agreement_event = sum(r["Stem_event_agreement"] == "YES" for r in site_out)
    write_tsv(Path(f"{base}_run_qc.tsv"),
              ["Sites", "Expanded_site_targets", "Threshold", "Parent_call_agreement_percent",
               "Child_call_agreement_percent", "Stem_event_agreement_percent", "Status"],
              [{"Sites": len(sites), "Expanded_site_targets": len(site_out), "Threshold": args.threshold,
                "Parent_call_agreement_percent": f"{100*agreement_parent/len(site_out):.4f}",
                "Child_call_agreement_percent": f"{100*agreement_child/len(site_out):.4f}",
                "Stem_event_agreement_percent": f"{100*agreement_event/len(site_out):.4f}", "Status": "PASS"}])


if __name__ == "__main__":
    main()
