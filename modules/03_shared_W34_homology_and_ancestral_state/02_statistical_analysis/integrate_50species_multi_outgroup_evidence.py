#!/usr/bin/env python3
"""Integrate clade-balanced outgroup evidence for 50-species focal intron sites.

This is a descriptive, auditable layer between focal-site membership and
phylogenetic ancestral-state reconstruction.  It deliberately treats extant
outgroups as evidence rather than as literal ancestors and gives each clade
one categorical vote so that the 11 nematodes cannot numerically overwhelm
smaller but phylogenetically closer flatworm groups.

Inputs are the three detailed files produced by
trace_intron_peak_origins_with_outgroups.py:

* *_focal_peak_origin_sites.tsv       one row per site x focal target
* *_focal_peak_species_state_matrix.tsv
* *_focal_peak_species_median_matrix.tsv

Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path


META = (
    "Homologous_site_ID",
    "Orthogroup",
    "Alignment_position",
    "Intron_phase",
    "Homology_confidence",
)
TARGET_TO_STATE = {"TREM34": "PEAK34", "CEST34": "PEAK34", "CEST73": "PEAK73"}
TARGETS = tuple(TARGET_TO_STATE)
RESOLVED_LENGTH = {"PEAK34", "PEAK73", "SHORT_OTHER", "INTERMEDIATE", "LONG_OTHER"}
PRESENT_STATES = RESOLVED_LENGTH | {"AMBIGUOUS", "PRESENT_NO_LENGTH"}
ALL_STATES = PRESENT_STATES | {"ABSENT", "OG_ABSENT", "UNKNOWN"}

# These are evidence strata, not a claim that all included taxa are equally
# close to the focal ancestor.  Monogenea is reported separately because it is
# the nearest sampled parasitic-flatworm comparison.
DEFAULT_OUTGROUP_GROUPS = (
    "Monogenea",
    "Rhabditophora",
    "Macrostomorpha",
    "Annelida",
    "Nematoda",
    "Vertebrata",
)
DEFAULT_CLOSE_GROUPS = ("Monogenea", "Rhabditophora", "Macrostomorpha")
DEFAULT_DISTANT_GROUPS = ("Annelida", "Nematoda", "Vertebrata")

GROUP_METRICS = (
    "Total_species",
    "Callable_species",
    "Present_species",
    "Absent_species",
    "Unresolved_species",
    "Resolved_length_species",
    "Same_peak_species",
    "Other_length_species",
    "Ambiguous_species",
    "Present_no_length_species",
    "Same_peak_fraction_resolved",
    "Other_length_fraction_resolved",
    "Presence_fraction_callable",
    "Absence_fraction_callable",
    "Median_length",
    "Pattern",
)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--origin-sites", required=True)
    p.add_argument("--state-matrix", required=True)
    p.add_argument("--median-matrix", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--outgroup-groups", default=",".join(DEFAULT_OUTGROUP_GROUPS))
    p.add_argument("--close-groups", default=",".join(DEFAULT_CLOSE_GROUPS))
    p.add_argument("--distant-groups", default=",".join(DEFAULT_DISTANT_GROUPS))
    p.add_argument("--group-consensus", type=float, default=0.70)
    p.add_argument("--absence-consensus", type=float, default=0.90)
    p.add_argument("--min-callable-fraction", type=float, default=0.50)
    p.add_argument("--min-callable-species", type=int, default=2)
    return p.parse_args()


def split_names(value: str) -> tuple[str, ...]:
    return tuple(x.strip() for x in value.split(",") if x.strip())


def fmt(value, digits: int = 6) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float):
        if math.isnan(value):
            return "NA"
        return f"{value:.{digits}f}"
    return str(value)


def parse_float(value: str) -> float | None:
    token = (value or "").strip()
    if token in {"", ".", "NA", "N/A", "None", "null"}:
        return None
    try:
        result = float(token)
    except ValueError:
        return None
    return result if math.isfinite(result) else None


def read_species_meta(path: str):
    order: list[str] = []
    species_to_group: dict[str, str] = {}
    by_group: dict[str, list[str]] = defaultdict(list)
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Species", "Group"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise RuntimeError(f"{path} must contain Species and Group columns")
        for line_no, row in enumerate(reader, 2):
            species = (row.get("Species") or "").strip()
            group = (row.get("Group") or "").strip()
            if not species or not group:
                raise RuntimeError(f"Blank Species/Group at {path}:{line_no}")
            if species in species_to_group:
                raise RuntimeError(f"Duplicate species in metadata: {species}")
            order.append(species)
            species_to_group[species] = group
            by_group[group].append(species)
    return order, species_to_group, dict(by_group)


def require_columns(fieldnames, required, path):
    if fieldnames is None:
        raise RuntimeError(f"Empty input: {path}")
    missing = sorted(set(required) - set(fieldnames))
    if missing:
        raise RuntimeError(f"Missing columns in {path}: {missing}")


def read_site_matrix(path: str, species_order: list[str], kind: str):
    records: dict[str, dict] = {}
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(reader.fieldnames, list(META) + species_order, path)
        for line_no, row in enumerate(reader, 2):
            site = (row.get("Homologous_site_ID") or "").strip()
            if not site:
                raise RuntimeError(f"Blank site ID at {path}:{line_no}")
            if site in records:
                raise RuntimeError(f"Duplicate site ID in {path}: {site}")
            if kind == "state":
                invalid = sorted({(row.get(s) or "").strip() for s in species_order} - ALL_STATES)
                if invalid:
                    raise RuntimeError(f"Invalid state(s) for {site} in {path}: {invalid}")
            records[site] = row
    return records


def minimum_callable(total_species: int, args: argparse.Namespace) -> int:
    if total_species <= 1:
        return 1
    return min(
        total_species,
        max(args.min_callable_species, math.ceil(total_species * args.min_callable_fraction)),
    )


def group_summary(
    species: list[str],
    state_row: dict,
    median_row: dict,
    target_state: str,
    args: argparse.Namespace,
) -> dict:
    counts = Counter((state_row.get(s) or "").strip() for s in species)
    total = len(species)
    callable_n = total - counts["OG_ABSENT"] - counts["UNKNOWN"]
    present_n = sum(counts[x] for x in PRESENT_STATES)
    absent_n = counts["ABSENT"]
    unresolved_n = counts["OG_ABSENT"] + counts["UNKNOWN"]
    resolved_n = sum(counts[x] for x in RESOLVED_LENGTH)
    same_n = counts[target_state]
    other_n = resolved_n - same_n
    same_fraction = same_n / resolved_n if resolved_n else None
    other_fraction = other_n / resolved_n if resolved_n else None
    presence_fraction = present_n / callable_n if callable_n else None
    absence_fraction = absent_n / callable_n if callable_n else None
    medians = [parse_float(median_row.get(s, "")) for s in species]
    medians = [x for x in medians if x is not None]
    median_length = statistics.median(medians) if medians else None

    min_callable = minimum_callable(total, args)
    if total == 1:
        state = (state_row.get(species[0]) or "").strip()
        if state == target_state:
            pattern = "SAME_PEAK_SINGLE"
        elif state in RESOLVED_LENGTH:
            pattern = "OTHER_LENGTH_SINGLE"
        elif state == "ABSENT":
            pattern = "ABSENT_SINGLE"
        elif state in PRESENT_STATES:
            pattern = "PRESENT_LENGTH_UNRESOLVED_SINGLE"
        else:
            pattern = "UNRESOLVED_SINGLE"
    elif callable_n < min_callable:
        pattern = "LOW_CALLABILITY"
    elif resolved_n >= min_callable and same_fraction is not None and same_fraction >= args.group_consensus:
        pattern = "SAME_PEAK_CONSENSUS"
    elif resolved_n >= min_callable and other_fraction is not None and other_fraction >= args.group_consensus:
        pattern = "OTHER_LENGTH_CONSENSUS"
    elif absence_fraction is not None and absence_fraction >= args.absence_consensus:
        pattern = "ABSENT_CONSENSUS"
    elif presence_fraction is not None and presence_fraction >= args.group_consensus:
        pattern = "PRESENT_MIXED_OR_LENGTH_UNRESOLVED"
    else:
        pattern = "MIXED_PRESENCE_ABSENCE"

    return {
        "Total_species": total,
        "Callable_species": callable_n,
        "Present_species": present_n,
        "Absent_species": absent_n,
        "Unresolved_species": unresolved_n,
        "Resolved_length_species": resolved_n,
        "Same_peak_species": same_n,
        "Other_length_species": other_n,
        "Ambiguous_species": counts["AMBIGUOUS"],
        "Present_no_length_species": counts["PRESENT_NO_LENGTH"],
        "Same_peak_fraction_resolved": same_fraction,
        "Other_length_fraction_resolved": other_fraction,
        "Presence_fraction_callable": presence_fraction,
        "Absence_fraction_callable": absence_fraction,
        "Median_length": median_length,
        "Pattern": pattern,
    }


def pattern_vote(pattern: str) -> str:
    if pattern.startswith("SAME_PEAK"):
        return "SAME"
    if pattern.startswith("OTHER_LENGTH"):
        return "OTHER"
    if pattern.startswith("ABSENT"):
        return "ABSENT"
    if pattern.startswith("PRESENT_"):
        return "PRESENT_UNRESOLVED"
    return "UNRESOLVED"


def broad_legacy(label: str) -> str:
    label = (label or "").upper()
    if "SAME_PEAK" in label:
        return "SAME_PEAK"
    if "REMODEL" in label:
        return "REMODELING"
    if "TARGET_LINEAGE_GAIN" in label:
        return "GAIN"
    if label.startswith("DEEP_"):
        return "DEEP_PRESENCE"
    if "COMPLEX" in label:
        return "COMPLEX"
    return "UNRESOLVED"


def integrate_hypothesis(
    summaries: dict[str, dict],
    close_groups: tuple[str, ...],
    distant_groups: tuple[str, ...],
    other_focal_pattern: str,
):
    close_votes = {g: pattern_vote(summaries[g]["Pattern"]) for g in close_groups}
    distant_votes = {g: pattern_vote(summaries[g]["Pattern"]) for g in distant_groups}
    cc = Counter(close_votes.values())
    dc = Counter(distant_votes.values())
    close_info = cc["SAME"] + cc["OTHER"] + cc["ABSENT"] + cc["PRESENT_UNRESOLVED"]
    distant_info = dc["SAME"] + dc["OTHER"] + dc["ABSENT"] + dc["PRESENT_UNRESOLVED"]

    if cc["SAME"]:
        if cc["OTHER"]:
            hypothesis = "ANCIENT_PRESENCE_WITH_LENGTH_HETEROGENEITY"
            broad = "REMODELING"
        else:
            hypothesis = "ANCIENT_SAME_PEAK_COMPATIBLE"
            broad = "SAME_PEAK"
    elif cc["OTHER"]:
        if cc["ABSENT"]:
            hypothesis = "ANCIENT_PRESENCE_REMODELING_WITH_OUTGROUP_LOSS"
        else:
            hypothesis = "ANCIENT_PRESENCE_LENGTH_REMODELING_SUPPORTED"
        broad = "REMODELING"
    elif cc["PRESENT_UNRESOLVED"]:
        hypothesis = "ANCIENT_PRESENCE_LENGTH_UNRESOLVED"
        broad = "UNRESOLVED"
    elif cc["ABSENT"] >= 2:
        if (other_focal_pattern or "").upper() == "ABSENT_CONSENSUS":
            hypothesis = "TARGET_LINEAGE_GAIN_SUPPORTED_BY_MULTIPLE_OUTGROUPS"
            broad = "GAIN"
        else:
            hypothesis = "TARGET_LINEAGE_GAIN_OR_COMPLEX_OUTGROUP_LOSS"
            broad = "COMPLEX"
    elif cc["ABSENT"] == 1:
        if dc["SAME"] + dc["OTHER"] + dc["PRESENT_UNRESOLVED"]:
            hypothesis = "DEEP_PRESENCE_CLOSE_OUTGROUP_LOSS_OR_RECURRENT_GAIN"
            broad = "DEEP_PRESENCE"
        else:
            hypothesis = "TARGET_LINEAGE_GAIN_POSSIBLE_SINGLE_CLOSE_OUTGROUP"
            broad = "GAIN"
    else:
        if dc["SAME"] + dc["OTHER"] + dc["PRESENT_UNRESOLVED"]:
            hypothesis = "DEEP_PRESENCE_CLOSE_OUTGROUP_UNRESOLVED"
            broad = "DEEP_PRESENCE"
        elif dc["ABSENT"] >= 2:
            hypothesis = "DISTANT_OUTGROUP_ABSENCE_CLOSE_DATA_UNRESOLVED"
            broad = "UNRESOLVED"
        else:
            hypothesis = "MULTI_OUTGROUP_UNRESOLVED"
            broad = "UNRESOLVED"

    mon_vote = close_votes.get("Monogenea", "UNRESOLVED")
    free_votes = [close_votes.get(g, "UNRESOLVED") for g in ("Rhabditophora", "Macrostomorpha")]
    compatible_present = {"SAME", "OTHER", "PRESENT_UNRESOLVED"}
    if (
        mon_vote in compatible_present
        and any(v in compatible_present for v in free_votes)
        and broad in {"SAME_PEAK", "REMODELING"}
    ):
        strength = "HIGH_NEAR_AND_FREE_LIVING_FLATWORM"
    elif close_info >= 2:
        strength = "HIGH_MULTI_CLOSE_CLADE"
    elif close_info == 1:
        strength = "MODERATE_SINGLE_CLOSE_CLADE"
    elif distant_info >= 2:
        strength = "SUPPORTING_DISTANT_ONLY"
    else:
        strength = "LOW"

    signature = ";".join(f"{g}={close_votes[g]}" for g in close_groups)
    signature += ";" + ";".join(f"{g}={distant_votes[g]}" for g in distant_groups)
    return hypothesis, broad, strength, signature, close_info, distant_info


def write_tsv(path: str, rows, fields):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    if not 0.5 <= args.group_consensus <= 1:
        raise RuntimeError("--group-consensus must be between 0.5 and 1")
    if not 0.5 <= args.absence_consensus <= 1:
        raise RuntimeError("--absence-consensus must be between 0.5 and 1")
    if not 0 < args.min_callable_fraction <= 1:
        raise RuntimeError("--min-callable-fraction must be in (0,1]")

    outgroup_groups = split_names(args.outgroup_groups)
    close_groups = split_names(args.close_groups)
    distant_groups = split_names(args.distant_groups)
    if set(close_groups) | set(distant_groups) != set(outgroup_groups):
        raise RuntimeError("Close and distant groups must partition --outgroup-groups")

    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)

    species_order, species_to_group, by_group = read_species_meta(args.species_meta)
    missing_groups = sorted(set(outgroup_groups) - set(by_group))
    if missing_groups:
        raise RuntimeError(f"Outgroup groups absent from species metadata: {missing_groups}")

    print("[1/4] Reading focal-site state and median matrices", file=sys.stderr, flush=True)
    states = read_site_matrix(args.state_matrix, species_order, "state")
    medians = read_site_matrix(args.median_matrix, species_order, "median")
    if set(states) != set(medians):
        only_state = sorted(set(states) - set(medians))[:10]
        only_median = sorted(set(medians) - set(states))[:10]
        raise RuntimeError(
            f"State/median site sets differ; state-only={only_state}, median-only={only_median}"
        )
    for site in states:
        for column in META:
            if states[site].get(column) != medians[site].get(column):
                raise RuntimeError(f"State/median metadata mismatch for {site}: {column}")

    print("[2/4] Integrating clade-balanced evidence", file=sys.stderr, flush=True)
    output_rows: list[dict] = []
    hypothesis_counts = Counter()
    pattern_counts = Counter()
    reclass_counts = Counter()
    target_totals = Counter()
    seen_sites = set()

    with open(args.origin_sites, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(
            reader.fieldnames,
            list(META) + ["Target_peak", "Target_membership_tier", "Origin_hypothesis", "Other_focal_pattern"],
            args.origin_sites,
        )
        origin_fields = list(reader.fieldnames or [])
        for line_no, row in enumerate(reader, 2):
            site = (row.get("Homologous_site_ID") or "").strip()
            target = (row.get("Target_peak") or "").strip().upper()
            if target not in TARGET_TO_STATE:
                raise RuntimeError(f"Unexpected target at {args.origin_sites}:{line_no}: {target}")
            if site not in states:
                raise RuntimeError(f"Origin site absent from state matrix: {site}")
            for column in META:
                if row.get(column) != states[site].get(column):
                    raise RuntimeError(f"Origin/state metadata mismatch for {site}: {column}")

            target_state = TARGET_TO_STATE[target]
            summaries = {
                group: group_summary(
                    by_group[group], states[site], medians[site], target_state, args
                )
                for group in outgroup_groups
            }
            hypothesis, broad, strength, signature, close_info, distant_info = integrate_hypothesis(
                summaries, close_groups, distant_groups, row.get("Other_focal_pattern", "")
            )
            legacy_broad = broad_legacy(row.get("Origin_hypothesis", ""))
            reclassified = "YES" if legacy_broad != broad else "NO"

            out = dict(row)
            out.update(
                {
                    "MO_Target_state": target_state,
                    "MO_Evidence_signature": signature,
                    "MO_Close_informative_clades": close_info,
                    "MO_Distant_informative_clades": distant_info,
                    "MO_Hypothesis": hypothesis,
                    "MO_Broad_class": broad,
                    "MO_Evidence_strength": strength,
                    "Legacy_broad_class": legacy_broad,
                    "MO_Reclassified": reclassified,
                }
            )
            for group in outgroup_groups:
                for metric in GROUP_METRICS:
                    out[f"MO_{group}_{metric}"] = fmt(summaries[group][metric])
                pattern_counts[(target, group, summaries[group]["Pattern"])] += 1

            output_rows.append(out)
            tier = (row.get("Target_membership_tier") or "NA").upper()
            hypothesis_counts[(target, tier, hypothesis, broad, strength)] += 1
            reclass_counts[(target, legacy_broad, broad)] += 1
            target_totals[target] += 1
            seen_sites.add(site)

    if seen_sites != set(states):
        missing = sorted(set(states) - seen_sites)[:10]
        raise RuntimeError(f"State-matrix sites absent from origin table: {missing}")

    appended_fields = [
        "MO_Target_state",
        "MO_Evidence_signature",
        "MO_Close_informative_clades",
        "MO_Distant_informative_clades",
        "MO_Hypothesis",
        "MO_Broad_class",
        "MO_Evidence_strength",
        "Legacy_broad_class",
        "MO_Reclassified",
    ]
    for group in outgroup_groups:
        appended_fields.extend(f"MO_{group}_{metric}" for metric in GROUP_METRICS)

    print("[3/4] Writing evidence and summary tables", file=sys.stderr, flush=True)
    evidence_path = args.out_prefix + "_multi_outgroup_site_evidence.tsv"
    write_tsv(evidence_path, output_rows, origin_fields + appended_fields)

    hypothesis_rows = []
    for key, count in sorted(hypothesis_counts.items()):
        target, tier, hypothesis, broad, strength = key
        hypothesis_rows.append(
            {
                "Target_peak": target,
                "Target_membership_tier": tier,
                "MO_Hypothesis": hypothesis,
                "MO_Broad_class": broad,
                "MO_Evidence_strength": strength,
                "Site_count": count,
                "Fraction_within_target": fmt(count / target_totals[target]),
            }
        )
    write_tsv(
        args.out_prefix + "_multi_outgroup_hypothesis_counts.tsv",
        hypothesis_rows,
        [
            "Target_peak", "Target_membership_tier", "MO_Hypothesis", "MO_Broad_class",
            "MO_Evidence_strength", "Site_count", "Fraction_within_target",
        ],
    )

    pattern_rows = [
        {
            "Target_peak": target,
            "Outgroup_group": group,
            "Pattern": pattern,
            "Site_count": count,
            "Fraction_within_target": fmt(count / target_totals[target]),
        }
        for (target, group, pattern), count in sorted(pattern_counts.items())
    ]
    write_tsv(
        args.out_prefix + "_multi_outgroup_pattern_counts.tsv",
        pattern_rows,
        ["Target_peak", "Outgroup_group", "Pattern", "Site_count", "Fraction_within_target"],
    )

    reclass_rows = [
        {
            "Target_peak": target,
            "Legacy_broad_class": legacy,
            "MO_Broad_class": revised,
            "Site_count": count,
            "Fraction_within_target": fmt(count / target_totals[target]),
        }
        for (target, legacy, revised), count in sorted(reclass_counts.items())
    ]
    write_tsv(
        args.out_prefix + "_multi_outgroup_reclassification.tsv",
        reclass_rows,
        ["Target_peak", "Legacy_broad_class", "MO_Broad_class", "Site_count", "Fraction_within_target"],
    )

    group_qc_rows = []
    for group in outgroup_groups:
        members = by_group[group]
        group_qc_rows.append(
            {
                "Group": group,
                "Role": "CLOSE" if group in close_groups else "DISTANT",
                "Species_count": len(members),
                "Species": ",".join(members),
                "Minimum_callable_for_consensus": minimum_callable(len(members), args),
                "Status": "PASS",
            }
        )
    write_tsv(
        args.out_prefix + "_multi_outgroup_group_qc.tsv",
        group_qc_rows,
        ["Group", "Role", "Species_count", "Species", "Minimum_callable_for_consensus", "Status"],
    )

    parameter_rows = [
        ("Interpretation", "Extant outgroups are evidence, not literal ancestors"),
        ("Clade_weighting", "one categorical vote per outgroup clade"),
        ("Outgroup_groups", ",".join(outgroup_groups)),
        ("Close_groups", ",".join(close_groups)),
        ("Distant_groups", ",".join(distant_groups)),
        ("Group_consensus", args.group_consensus),
        ("Absence_consensus", args.absence_consensus),
        ("Min_callable_fraction", args.min_callable_fraction),
        ("Min_callable_species", args.min_callable_species),
        ("Singleton_rule", "reported as single-species evidence; never called group consensus"),
        ("Role_in_pipeline", "descriptive evidence integration before phylogenetic ASR"),
    ]
    write_tsv(
        args.out_prefix + "_multi_outgroup_analysis_parameters.tsv",
        [{"Parameter": k, "Value": v} for k, v in parameter_rows],
        ["Parameter", "Value"],
    )

    run_rows = [
        {"Metric": "Run_status", "Value": "PASS"},
        {"Metric": "Species_in_metadata", "Value": len(species_order)},
        {"Metric": "Outgroup_groups", "Value": len(outgroup_groups)},
        {"Metric": "State_matrix_sites", "Value": len(states)},
        {"Metric": "Median_matrix_sites", "Value": len(medians)},
        {"Metric": "Unique_origin_sites", "Value": len(seen_sites)},
        {"Metric": "Origin_target_records", "Value": len(output_rows)},
        {"Metric": "TREM34_records", "Value": target_totals["TREM34"]},
        {"Metric": "CEST34_records", "Value": target_totals["CEST34"]},
        {"Metric": "CEST73_records", "Value": target_totals["CEST73"]},
        {"Metric": "Metadata_conflicts", "Value": 0},
        {"Metric": "Missing_site_conflicts", "Value": 0},
    ]
    write_tsv(args.out_prefix + "_multi_outgroup_run_qc.tsv", run_rows, ["Metric", "Value"])

    print("[4/4] DONE", file=sys.stderr, flush=True)
    print(f"Sites: {len(seen_sites):,}; target records: {len(output_rows):,}", file=sys.stderr)
    print(f"Evidence table: {evidence_path}", file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr, flush=True)
        sys.exit(1)
