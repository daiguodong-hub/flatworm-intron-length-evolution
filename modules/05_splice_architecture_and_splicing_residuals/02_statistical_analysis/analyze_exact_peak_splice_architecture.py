#!/usr/bin/env python3
"""Test exact 34/73-bp splice architecture against adjacent lengths.

The analysis uses species as the inferential unit. YTNAY branch-point calls are
heuristic; five selection rules are reported so no conclusion depends on a
single assumed preferred branch-point distance.
"""

import argparse
import csv
import math
import random
from collections import defaultdict
from pathlib import Path


Y = set("CT")
BASES = set("ACGT")
TARGETS = {
    "TREM34": ("Trematoda", 34),
    "CEST34": ("Cestoda", 34),
    "CEST73": ("Cestoda", 73),
}
RULES = ("closest20", "closest25", "closest30", "nearest3ss", "farthest3ss")
BP_METRICS = {
    "BP_to_3SS", "Donor_to_BP", "AG_between_BP_and_3SS",
    "BP_to_PPT_start_gap",
}
METRICS = (
    "GT_AG", "PPT20_Y", "PPT30_Y", "PPT_best10_Y", "PPT_longest_Y_run",
    "PPT_end_to_3SS", "Nearest_upstream_AG_to_3SS", "Upstream_AG_count30",
    "YTNAY_candidate_count", "BP_to_3SS", "Donor_to_BP",
    "AG_between_BP_and_3SS", "BP_to_PPT_start_gap",
)


def args():
    p = argparse.ArgumentParser()
    p.add_argument("--features", required=True, type=Path)
    p.add_argument("--output-prefix", required=True, type=Path)
    p.add_argument("--neighbor-radius", type=int, default=5)
    p.add_argument("--min-target-n", type=int, default=20)
    p.add_argument("--min-bin-n", type=int, default=5)
    p.add_argument("--min-control-bins", type=int, default=4)
    p.add_argument("--bootstrap", type=int, default=20000)
    p.add_argument("--seed", type=int, default=20260912)
    return p.parse_args()


def finite(x):
    return x is not None and math.isfinite(x)


def mean(x):
    z = [v for v in x if finite(v)]
    return sum(z) / len(z) if z else math.nan


def quantile(x, q):
    z = sorted(v for v in x if finite(v))
    if not z:
        return math.nan
    pos = (len(z) - 1) * q
    lo, hi = int(math.floor(pos)), int(math.ceil(pos))
    return z[lo] if lo == hi else z[lo] * (hi - pos) + z[hi] * (pos - lo)


def ytnay(seq):
    out, L = [], len(seq)
    for i in range(max(0, L - 52), max(0, L - 11)):
        m = seq[i:i + 5]
        if len(m) == 5 and m[0] in Y and m[1] == "T" and m[3] == "A" and m[4] in Y:
            d = L - (i + 3)
            if 10 <= d <= 50:
                out.append((d, i + 3, m))
    return out


def choose_bp(cands, rule):
    if not cands:
        return None
    if rule.startswith("closest"):
        target = int(rule.replace("closest", ""))
        return min(cands, key=lambda z: (abs(z[0] - target), z[0]))
    if rule == "nearest3ss":
        return min(cands, key=lambda z: z[0])
    return max(cands, key=lambda z: z[0])


def best_ppt(seq):
    region_start, region_end = max(0, len(seq) - 32), max(0, len(seq) - 2)
    region = seq[region_start:region_end]
    best_y, best_start = math.nan, None
    if len(region) >= 10:
        candidates = []
        for i in range(len(region) - 9):
            frac = sum(b in Y for b in region[i:i + 10]) / 10
            candidates.append((frac, i))
        best_y, local = max(candidates, key=lambda z: (z[0], z[1]))
        best_start = region_start + local
    runs, start = [], None
    for i, b in enumerate(region):
        if b in Y and start is None:
            start = i
        if b not in Y and start is not None:
            runs.append((i - start, start, i - 1)); start = None
    if start is not None:
        runs.append((len(region) - start, start, len(region) - 1))
    if runs:
        length, st, en = max(runs, key=lambda z: (z[0], z[2]))
        end_gap = region_end - (region_start + en + 1)
    else:
        length, end_gap = 0, math.nan
    return best_y, best_start, length, end_gap


def ag_positions(seq):
    return [i for i in range(0, len(seq) - 2) if seq[i:i + 2] == "AG"]


def features(seq, rule):
    L = len(seq)
    ppt_best, ppt_start, ppt_run, ppt_gap = best_ppt(seq)
    ag = ag_positions(seq)
    cands = ytnay(seq)
    bp = choose_bp(cands, rule)
    ppt20 = seq[max(0, L - 22):max(0, L - 2)]
    ppt30 = seq[max(0, L - 32):max(0, L - 2)]
    result = {
        "GT_AG": 1.0 if seq[:2] == "GT" and seq[-2:] == "AG" else 0.0,
        "PPT20_Y": sum(b in Y for b in ppt20) / len(ppt20) if ppt20 else math.nan,
        "PPT30_Y": sum(b in Y for b in ppt30) / len(ppt30) if ppt30 else math.nan,
        "PPT_best10_Y": ppt_best,
        "PPT_longest_Y_run": float(ppt_run),
        "PPT_end_to_3SS": float(ppt_gap),
        "Nearest_upstream_AG_to_3SS": float(min((L - (i + 2) for i in ag), default=math.nan)),
        "Upstream_AG_count30": float(sum(i >= L - 32 for i in ag)),
        "YTNAY_candidate_count": float(len(cands)),
    }
    if bp:
        dist, apos, _ = bp
        result.update({
            "BP_to_3SS": float(dist),
            "Donor_to_BP": float(apos + 1),
            "AG_between_BP_and_3SS": float(sum(i > apos for i in ag)),
            "BP_to_PPT_start_gap": float((ppt_start - apos) if ppt_start is not None else math.nan),
        })
    else:
        result.update({k: math.nan for k in
                       ("BP_to_3SS", "Donor_to_BP", "AG_between_BP_and_3SS", "BP_to_PPT_start_gap")})
    return result


def bootstrap_ci(x, n, rng):
    if len(x) < 2:
        return math.nan, math.nan
    vals = [sum(x[rng.randrange(len(x))] for _ in x) / len(x) for _ in range(n)]
    return quantile(vals, .025), quantile(vals, .975)


def signflip_p(x, rng, iterations=200000):
    obs = abs(mean(x))
    if len(x) <= 18:
        total, extreme = 1 << len(x), 0
        for mask in range(total):
            value = sum(v if mask & (1 << i) else -v for i, v in enumerate(x)) / len(x)
            extreme += abs(value) >= obs - 1e-15
        return extreme / total
    extreme = 0
    for _ in range(iterations):
        value = sum(v if rng.random() < .5 else -v for v in x) / len(x)
        extreme += abs(value) >= obs
    return (extreme + 1) / (iterations + 1)


def bh(rows):
    valid = sorted(((r["P_value"], i) for i, r in enumerate(rows) if finite(r["P_value"])))
    q = [math.nan] * len(rows); running = 1.0; m = len(valid)
    for rank in range(m, 0, -1):
        p, idx = valid[rank - 1]
        running = min(running, p * m / rank); q[idx] = running
    for i, value in enumerate(q):
        rows[i]["BH_Q"] = value


def write(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0]) if rows else ["Status"]
    with path.open("w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        if rows: w.writerows(rows)


def main():
    a = args()
    if a.bootstrap < 1000 or a.neighbor_radius < 2:
        raise ValueError("bootstrap must be >=1000 and neighbor-radius >=2")
    bins = defaultdict(lambda: defaultdict(list))
    counts = defaultdict(int)
    species_group = {}
    required = {"Species", "Group", "Intron_length", "Full_intron_sequence", "Sequence_status"}
    with a.features.open(encoding="utf-8", errors="replace", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        missing = required - set(reader.fieldnames or [])
        if missing: raise RuntimeError(f"Missing feature columns: {sorted(missing)}")
        for row in reader:
            sp, group = row["Species"].strip(), row["Group"].strip()
            species_group.setdefault(sp, group)
            if species_group[sp] != group: raise RuntimeError(f"Conflicting group for {sp}")
            try: L = int(row["Intron_length"])
            except ValueError: continue
            if not any(abs(L - target) <= a.neighbor_radius for _, target in TARGETS.values()):
                continue
            seq = row["Full_intron_sequence"].strip().upper()
            if len(seq) != L or set(seq) - BASES: continue
            counts[(sp, L)] += 1
            for rule in RULES:
                f = features(seq, rule)
                for metric, value in f.items():
                    if metric not in BP_METRICS and rule != "closest25":
                        continue
                    stored_rule = rule if metric in BP_METRICS else "not_applicable"
                    if finite(value): bins[(sp, group, L, stored_rule)][metric].append(value)

    species_rows, contrast_rows = [], []
    for name, (target_group, target) in TARGETS.items():
        for sp, group in species_group.items():
            if group != target_group: continue
            target_n = counts.get((sp, target), 0)
            for metric in METRICS:
                metric_rules = RULES if metric in BP_METRICS else ("not_applicable",)
                for rule in metric_rules:
                    tkey = (sp, group, target, rule)
                    tvals = bins[tkey].get(metric, [])
                    length_means, control_n = [], 0
                    for L in range(target - a.neighbor_radius, target + a.neighbor_radius + 1):
                        if L == target or counts.get((sp, L), 0) < a.min_bin_n: continue
                        vals = bins[(sp, group, L, rule)].get(metric, [])
                        if len(vals) >= a.min_bin_n:
                            length_means.append(mean(vals)); control_n += len(vals)
                    ok = target_n >= a.min_target_n and len(tvals) >= a.min_target_n and len(length_means) >= a.min_control_bins
                    row = {"Peak": name, "Species": sp, "Group": group, "Target_length": target,
                           "BP_rule": rule, "Metric": metric, "Target_n": len(tvals),
                           "Control_bins": len(length_means), "Control_introns": control_n,
                           "Target_mean": mean(tvals), "Neighbor_length_bin_mean": mean(length_means),
                           "Exact_minus_neighbor": mean(tvals) - mean(length_means) if ok else math.nan,
                           "Status": "PASS" if ok else "INSUFFICIENT"}
                    species_rows.append(row)

    # Direct Cestoda exact 73 versus exact 34, within species.
    for sp, group in species_group.items():
        if group != "Cestoda": continue
        for metric in METRICS:
            metric_rules = RULES if metric in BP_METRICS else ("not_applicable",)
            for rule in metric_rules:
                a34 = bins[(sp, group, 34, rule)].get(metric, [])
                a73 = bins[(sp, group, 73, rule)].get(metric, [])
                ok = len(a34) >= a.min_target_n and len(a73) >= a.min_target_n
                species_rows.append({"Peak": "CEST73_VS_CEST34", "Species": sp, "Group": group,
                    "Target_length": "73_vs_34", "BP_rule": rule, "Metric": metric,
                    "Target_n": len(a73), "Control_bins": 1, "Control_introns": len(a34),
                    "Target_mean": mean(a73), "Neighbor_length_bin_mean": mean(a34),
                    "Exact_minus_neighbor": mean(a73) - mean(a34) if ok else math.nan,
                    "Status": "PASS" if ok else "INSUFFICIENT"})

    rng = random.Random(a.seed)
    grouped = defaultdict(list)
    for r in species_rows:
        if r["Status"] == "PASS" and finite(r["Exact_minus_neighbor"]):
            grouped[(r["Peak"], r["BP_rule"], r["Metric"])].append(float(r["Exact_minus_neighbor"]))
    for (peak, rule, metric), vals in sorted(grouped.items()):
        lo, hi = bootstrap_ci(vals, a.bootstrap, rng)
        contrast_rows.append({"Peak": peak, "BP_rule": rule, "Metric": metric,
            "N_species": len(vals), "Mean_species_effect": mean(vals),
            "Median_species_effect": quantile(vals, .5), "Bootstrap95_low": lo,
            "Bootstrap95_high": hi, "P_value": signflip_p(vals, rng),
            "Species_positive": sum(v > 0 for v in vals),
            "Species_negative": sum(v < 0 for v in vals),
            "CI_excludes_zero": "YES" if lo > 0 or hi < 0 else "NO"})
    bh(contrast_rows)

    prefix = a.output_prefix
    write(Path(str(prefix) + "_species_effects.tsv"), species_rows)
    write(Path(str(prefix) + "_contrast_summary.tsv"), contrast_rows)
    primary = [dict(r) for r in contrast_rows
               if r["BP_rule"] in ("not_applicable", "closest25")]
    # The primary family is corrected independently of exploratory BP rules.
    bh(primary)
    write(Path(str(prefix) + "_primary_results.tsv"), primary)
    sensitivity = []
    keys = sorted({(r["Peak"], r["Metric"]) for r in contrast_rows
                   if r["Metric"] in BP_METRICS})
    for peak, metric in keys:
        g = [r for r in contrast_rows if r["Peak"] == peak and r["Metric"] == metric]
        signs = {"POS" if r["Mean_species_effect"] > 0 else "NEG" if r["Mean_species_effect"] < 0 else "ZERO" for r in g}
        sensitivity.append({"Peak": peak, "Metric": metric, "Rules_available": len(g),
            "All_rules_same_direction": "YES" if len(signs) == 1 else "NO",
            "Rules_CI_excluding_zero": sum(r["CI_excludes_zero"] == "YES" for r in g),
            "Minimum_species": min((r["N_species"] for r in g), default=0)})
    write(Path(str(prefix) + "_bp_rule_sensitivity.tsv"), sensitivity)
    params = [
        {"Parameter": "Feature_table", "Value": str(a.features)},
        {"Parameter": "Exact_targets", "Value": "Trematoda:34;Cestoda:34,73"},
        {"Parameter": "Neighbor_control", "Value": f"target +/- {a.neighbor_radius} bp excluding target; equal weight per exact-length bin"},
        {"Parameter": "Inference_unit", "Value": "species"},
        {"Parameter": "Branchpoint_definition", "Value": "YTNAY heuristic candidates 10-50 nt upstream of 3SS"},
        {"Parameter": "Branchpoint_sensitivity", "Value": ";".join(RULES)},
        {"Parameter": "Bootstrap_replicates", "Value": a.bootstrap},
    ]
    write(Path(str(prefix) + "_analysis_parameters.tsv"), params)
    qc = [
        {"Metric": "Input_species", "Value": len(species_group)},
        {"Metric": "Species_effect_rows", "Value": len(species_rows)},
        {"Metric": "Contrast_rows", "Value": len(contrast_rows)},
        {"Metric": "Primary_result_rows", "Value": len(primary)},
        {"Metric": "Primary_tests_with_at_least_3_species", "Value": sum(r["N_species"] >= 3 for r in primary)},
        {"Metric": "Run_status", "Value": "PASS" if len(species_group) == 50 and primary else "REVIEW_REQUIRED"},
    ]
    write(Path(str(prefix) + "_run_qc.tsv"), qc)
    print(f"Completed: species={len(species_group)}; primary tests={len(primary)}; status={qc[-1]['Value']}")


if __name__ == "__main__":
    main()
