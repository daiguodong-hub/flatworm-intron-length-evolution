#!/usr/bin/env python3
"""Integrate IQ-TREE presence and conditional length ASR results by site.

The two characters are kept separate during inference.  This script only joins
their posterior calls after inference and never treats intron absence as an
OTHER-length state.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


KEY_NODES = (
    "ANC_PLATYHELMINTHES_SAMPLED",
    "ANC_NEODERMATA",
    "ANC_CESTODA_TREMATODA",
    "ANC_CESTODA",
    "ANC_TREMATODA",
)


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def read_state(path: Path, nodes: set[str], length_model: bool):
    rows = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        data = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(data, delimiter="\t")
        expected = {"Node", "Site", "State", "p_0", "p_1"}
        if length_model:
            expected.add("p_2")
        missing = expected.difference(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"{path}: missing columns: {sorted(missing)}")
        for row in reader:
            if row["Node"] not in nodes:
                continue
            key = (row["Node"], int(row["Site"]))
            if key in rows:
                raise RuntimeError(f"{path}: duplicate node/site {key}")
            values = {
                "state": row["State"],
                "p0": float(row["p_0"]),
                "p1": float(row["p_1"]),
            }
            if length_model:
                values["p2"] = float(row["p_2"])
            rows[key] = values
    return rows


def joint_call(pres, length, threshold: float):
    if pres["p0"] >= threshold:
        return "ABSENT"
    if pres["p1"] < threshold:
        return "PRESENCE_UNCERTAIN"
    probs = {"P34": length["p0"], "P73": length["p1"], "OTHER": length["p2"]}
    best = max(probs, key=probs.get)
    return best if probs[best] >= threshold else "LENGTH_UNCERTAIN"


def stem_event(parent: str, child: str, target: str):
    if child in {"PRESENCE_UNCERTAIN", "LENGTH_UNCERTAIN"}:
        return "CROWN_UNCERTAIN"
    if child == "ABSENT":
        return "CROWN_ABSENT"
    if child != target:
        return "CROWN_OTHER_STATE"
    if parent == "ABSENT":
        return "GAIN"
    if parent == "OTHER":
        return f"OTHER_TO_{target}_REMODELING"
    if parent == target:
        return f"{target}_RETENTION"
    if parent in {"P34", "P73"}:
        return f"{parent}_TO_{target}"
    if parent == "PRESENCE_UNCERTAIN":
        return "ANCESTRAL_PRESENCE_UNCERTAIN"
    return "ANCESTRAL_LENGTH_UNCERTAIN"


def write_tsv(path: Path, fieldnames, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def expand_targets(target_set: str):
    for item in target_set.split("|"):
        if item == "TREM34":
            yield "Trematoda", "P34", "ANC_TREMATODA"
        elif item == "CEST34":
            yield "Cestoda", "P34", "ANC_CESTODA"
        elif item == "CEST73":
            yield "Cestoda", "P73", "ANC_CESTODA"
        else:
            raise RuntimeError(f"Unknown target label: {item}")


def summarize_dataset(label, map_path, presence_path, length_path, threshold):
    map_rows = list(read_tsv(map_path))
    numbers = [int(row["Site_number"]) for row in map_rows]
    if sorted(numbers) != list(range(1, len(map_rows) + 1)):
        raise RuntimeError(f"{label}: Site_number is not unique and continuous")

    nodes = set(KEY_NODES)
    presence = read_state(presence_path, nodes, False)
    length = read_state(length_path, nodes, True)
    expected = len(map_rows) * len(nodes)
    if len(presence) != expected or len(length) != expected:
        raise RuntimeError(
            f"{label}: incomplete state rows; expected {expected}, "
            f"presence={len(presence)}, length={len(length)}"
        )

    site_rows = []
    node_counter = Counter()
    posterior_sums = defaultdict(lambda: {"n": 0, "p_abs": 0.0, "p_pres": 0.0,
                                          "p34": 0.0, "p73": 0.0, "pother": 0.0})
    precursor_counter = Counter()
    event_counter = Counter()

    for meta in map_rows:
        site = int(meta["Site_number"])
        calls = {}
        for node in KEY_NODES:
            p = presence[(node, site)]
            l = length[(node, site)]
            call = joint_call(p, l, threshold)
            calls[node] = call
            node_counter[(label, meta["Overlap_class"], node, call)] += 1
            acc = posterior_sums[(label, meta["Overlap_class"], node)]
            acc["n"] += 1
            acc["p_abs"] += p["p0"]
            acc["p_pres"] += p["p1"]
            acc["p34"] += l["p0"]
            acc["p73"] += l["p1"]
            acc["pother"] += l["p2"]

        parent_node = "ANC_CESTODA_TREMATODA"
        parent_call = calls[parent_node]
        for lineage, target_state, child_node in expand_targets(meta["Target_set"]):
            child_call = calls[child_node]
            event = stem_event(parent_call, child_call, target_state)
            precursor_counter[(label, meta["Overlap_class"], lineage, target_state, parent_call)] += 1
            precursor_counter[(label, "ALL_TARGET_CLASSES", lineage, target_state, parent_call)] += 1
            event_counter[(label, meta["Overlap_class"], lineage, target_state, event)] += 1
            event_counter[(label, "ALL_TARGET_CLASSES", lineage, target_state, event)] += 1
            pp = presence[(parent_node, site)]
            pl = length[(parent_node, site)]
            cp = presence[(child_node, site)]
            cl = length[(child_node, site)]
            site_rows.append({
                "Dataset": label,
                "Site_number": site,
                "Homologous_site_ID": meta["Homologous_site_ID"],
                "Overlap_class": meta["Overlap_class"],
                "Target_lineage": lineage,
                "Target_state": target_state,
                "Parent_node": parent_node,
                "Parent_joint_call": parent_call,
                "Parent_P_absent": f"{pp['p0']:.5f}",
                "Parent_P_present": f"{pp['p1']:.5f}",
                "Parent_P34_given_present": f"{pl['p0']:.5f}",
                "Parent_P73_given_present": f"{pl['p1']:.5f}",
                "Parent_POTHER_given_present": f"{pl['p2']:.5f}",
                "Child_node": child_node,
                "Child_joint_call": child_call,
                "Child_P_absent": f"{cp['p0']:.5f}",
                "Child_P_present": f"{cp['p1']:.5f}",
                "Child_P34_given_present": f"{cl['p0']:.5f}",
                "Child_P73_given_present": f"{cl['p1']:.5f}",
                "Child_POTHER_given_present": f"{cl['p2']:.5f}",
                "Stem_event_call": event,
            })

    return map_rows, site_rows, node_counter, posterior_sums, precursor_counter, event_counter


def counter_to_rows(counter, key_names):
    totals = defaultdict(int)
    for key, count in counter.items():
        totals[key[:-1]] += count
    rows = []
    for key, count in sorted(counter.items()):
        total = totals[key[:-1]]
        row = dict(zip(key_names, key))
        row.update({"Count": count, "Total": total, "Percent": f"{100.0 * count / total:.4f}"})
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--main-map", type=Path, required=True)
    parser.add_argument("--main-presence", type=Path, required=True)
    parser.add_argument("--main-length", type=Path, required=True)
    parser.add_argument("--strict-map", type=Path, required=True)
    parser.add_argument("--strict-presence", type=Path, required=True)
    parser.add_argument("--strict-length", type=Path, required=True)
    parser.add_argument("--fixed-main-presence", type=Path)
    parser.add_argument("--fixed-main-length", type=Path)
    parser.add_argument("--fixed-strict-presence", type=Path)
    parser.add_argument("--fixed-strict-length", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--prefix", default="All_50_species_joint_asr")
    parser.add_argument("--threshold", type=float, default=0.70)
    args = parser.parse_args()
    if not 0.5 < args.threshold <= 1.0:
        raise ValueError("--threshold must be in (0.5, 1.0]")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    specs = [
        ("MAIN", args.main_map, args.main_presence, args.main_length),
        ("ALL_STRICT", args.strict_map, args.strict_presence, args.strict_length),
    ]
    if bool(args.fixed_main_presence) != bool(args.fixed_main_length):
        raise ValueError("Provide both --fixed-main-presence and --fixed-main-length")
    if bool(args.fixed_strict_presence) != bool(args.fixed_strict_length):
        raise ValueError("Provide both --fixed-strict-presence and --fixed-strict-length")
    if args.fixed_main_presence:
        specs.append(("MAIN_FIXED", args.main_map, args.fixed_main_presence, args.fixed_main_length))
    if args.fixed_strict_presence:
        specs.append(("ALL_STRICT_FIXED", args.strict_map, args.fixed_strict_presence, args.fixed_strict_length))
    all_sites = []
    all_node = Counter()
    all_posterior = {}
    all_precursor = Counter()
    all_event = Counter()
    qc_rows = []
    for label, map_path, presence_path, length_path in specs:
        maps, sites, node, posterior, precursor, event = summarize_dataset(
            label, map_path, presence_path, length_path, args.threshold
        )
        all_sites.extend(sites)
        all_node.update(node)
        all_posterior.update(posterior)
        all_precursor.update(precursor)
        all_event.update(event)
        qc_rows.append({
            "Dataset": label,
            "Mapped_sites": len(maps),
            "Expanded_site_targets": len(sites),
            "Threshold": args.threshold,
            "Status": "PASS",
        })

    base = args.output_dir / args.prefix
    site_fields = list(all_sites[0])
    write_tsv(Path(f"{base}_site_classifications.tsv"), site_fields, all_sites)
    write_tsv(
        Path(f"{base}_node_state_summary.tsv"),
        ["Dataset", "Overlap_class", "Node", "Joint_state", "Count", "Total", "Percent"],
        counter_to_rows(all_node, ["Dataset", "Overlap_class", "Node", "Joint_state"]),
    )
    posterior_rows = []
    for (dataset, overlap_class, node), acc in sorted(all_posterior.items()):
        n = acc["n"]
        posterior_rows.append({
            "Dataset": dataset,
            "Overlap_class": overlap_class,
            "Node": node,
            "Sites": n,
            "Mean_P_absent": f"{acc['p_abs'] / n:.6f}",
            "Mean_P_present": f"{acc['p_pres'] / n:.6f}",
            "Mean_P34_given_present": f"{acc['p34'] / n:.6f}",
            "Mean_P73_given_present": f"{acc['p73'] / n:.6f}",
            "Mean_POTHER_given_present": f"{acc['pother'] / n:.6f}",
        })
    write_tsv(
        Path(f"{base}_node_mean_posteriors.tsv"),
        ["Dataset", "Overlap_class", "Node", "Sites", "Mean_P_absent", "Mean_P_present",
         "Mean_P34_given_present", "Mean_P73_given_present", "Mean_POTHER_given_present"],
        posterior_rows,
    )
    write_tsv(
        Path(f"{base}_precursor_summary.tsv"),
        ["Dataset", "Overlap_class", "Target_lineage", "Target_state", "Precursor_state", "Count", "Total", "Percent"],
        counter_to_rows(all_precursor, ["Dataset", "Overlap_class", "Target_lineage", "Target_state", "Precursor_state"]),
    )
    write_tsv(
        Path(f"{base}_stem_event_summary.tsv"),
        ["Dataset", "Overlap_class", "Target_lineage", "Target_state", "Stem_event", "Count", "Total", "Percent"],
        counter_to_rows(all_event, ["Dataset", "Overlap_class", "Target_lineage", "Target_state", "Stem_event"]),
    )
    write_tsv(
        Path(f"{base}_run_qc.tsv"),
        ["Dataset", "Mapped_sites", "Expanded_site_targets", "Threshold", "Status"],
        qc_rows,
    )


if __name__ == "__main__":
    main()
