#!/usr/bin/env python3
"""Site-bootstrap fixed-topology spliceosome lineage-rate contrasts.

Alignment columns are sampled with replacement.  Each replicate retains the
component-specific substitution model and pruned species-tree topology from the
observed analysis.  The script also evaluates whether observed crown contrasts
depend on very short optimized protein branches.
"""

import argparse
import csv
import hashlib
import math
import os
import random
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from audit_priority_spliceosome_gene_trees import parse_newick, read_fasta, read_tsv, write_fasta, write_tsv
from summarize_fixed_topology_protein_rates import edge_lengths, quantile, reference_edges


CONTRASTS = (
    ("STEM", "CESTODA_STEM", "TREMATODA_STEM", "ALL"),
    ("CROWN_ALL", "CESTODA_CROWN", "TREMATODA_CROWN", "ALL"),
    ("CROWN_INTERNAL", "CESTODA_CROWN", "TREMATODA_CROWN", "INTERNAL"),
    ("CROWN_TERMINAL", "CESTODA_CROWN", "TREMATODA_CROWN", "TERMINAL"),
)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model-fits", required=True)
    p.add_argument("--observed-contrasts", required=True)
    p.add_argument("--observed-branch-rates", required=True)
    p.add_argument("--species-meta", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--output-prefix", required=True)
    p.add_argument("--scopes", default="PRIMARY,NO_FOCAL_LONG")
    p.add_argument("--replicates", type=int, default=20)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--iqtree", default="auto")
    p.add_argument("--seed", type=int, default=20260914)
    p.add_argument("--protein-branch-floors", default="0,1e-6,1e-5,1e-4")
    p.add_argument("--keep-work", action="store_true")
    return p.parse_args()


def resolve_iqtree(value):
    if value != "auto":
        hit = shutil.which(value)
        if hit:
            return hit
        path = Path(value).expanduser()
        if path.is_file():
            return str(path.resolve())
        raise RuntimeError(f"IQ-TREE executable not found: {value}")
    for candidate in ("iqtree3", "iqtree"):
        hit = shutil.which(candidate)
        if hit:
            return hit
    raise RuntimeError("Neither iqtree3 nor iqtree was found in PATH")


def stable_seed(base, component, scope, replicate):
    text = f"{base}|{component}|{scope}|{replicate}".encode()
    return int.from_bytes(hashlib.sha256(text).digest()[:4], "big")


def median(values):
    values = sorted(values)
    if not values:
        return None
    n = len(values)
    return values[n // 2] if n % 2 else (values[n // 2 - 1] + values[n // 2]) / 2


def fmt(value):
    if value is None or not math.isfinite(value):
        return "NA"
    return f"{value:.10g}"


def resample_alignment(sequences, seed):
    names = list(sequences)
    lengths = {len(sequences[x]) for x in names}
    if len(lengths) != 1:
        raise RuntimeError(f"Unequal alignment lengths: {sorted(lengths)}")
    length = next(iter(lengths))
    rng = random.Random(seed)
    indices = [rng.randrange(length) for _ in range(length)]
    return [(name, "".join(sequences[name][i] for i in indices)) for name in names]


def compute_contrasts(reference_path, protein_path, species_group, protein_floor=0.0):
    reference_root = parse_newick(Path(reference_path).read_text(encoding="utf-8-sig").strip())
    protein_root = parse_newick(Path(protein_path).read_text(encoding="utf-8-sig").strip())
    ref_rows, ref_tips = reference_edges(reference_root, species_group)
    protein_lengths, _, protein_tips = edge_lengths(protein_root)
    if ref_tips != protein_tips:
        raise RuntimeError("Reference/protein tree tip mismatch")
    if {r["split"] for r in ref_rows} != set(protein_lengths):
        raise RuntimeError("Reference/protein tree split mismatch")
    total_ref = sum(r["reference_length"] for r in ref_rows)
    total_protein = sum(protein_lengths.values())
    if total_ref <= 0 or total_protein <= 0:
        raise RuntimeError("Non-positive total tree length")
    grouped = defaultdict(list)
    for row in ref_rows:
        ref = row["reference_length"]
        protein = protein_lengths[row["split"]]
        if ref <= 1e-10 or protein <= protein_floor:
            continue
        value = math.log2((protein / total_protein) / (ref / total_ref))
        grouped[(row["regime"], row["branch_type"])].append(value)
        grouped[(row["regime"], "ALL")].append(value)
    output = []
    for name, left_regime, right_regime, branch_type in CONTRASTS:
        left = median(grouped.get((left_regime, branch_type), []))
        right = median(grouped.get((right_regime, branch_type), []))
        effect = left - right if left is not None and right is not None else None
        output.append({
            "Contrast": name,
            "Cestoda_median": left,
            "Trematoda_median": right,
            "Effect": effect,
            "Cestoda_branches": len(grouped.get((left_regime, branch_type), [])),
            "Trematoda_branches": len(grouped.get((right_regime, branch_type), [])),
        })
    return output


def write_result(path, rows):
    fields = ["Protein_branch_floor", "Contrast", "Cestoda_median", "Trematoda_median", "Effect", "Cestoda_branches", "Trematoda_branches"]
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: fmt(row[k]) if k in {"Cestoda_median", "Trematoda_median", "Effect"} else row[k] for k in fields})


def read_result(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run_replicate(task):
    fit, replicate, executable, species_group, work_root, result_root, base_seed, floors, keep_work = task
    component, scope, og = fit["Component"], fit["Scope"], fit["Orthogroup"]
    result_path = result_root / f"{component}.{og}.{scope}.rep{replicate:04d}.floors.tsv"
    if result_path.is_file() and result_path.stat().st_size > 0:
        return component, scope, replicate, "REUSED", result_path, ""
    rep_seed = stable_seed(base_seed, component, scope, replicate)
    work = work_root / scope / component / f"rep{replicate:04d}"
    work.mkdir(parents=True, exist_ok=True)
    alignment = read_fasta(fit["Alignment_FASTA"])
    boot = work / "bootstrap.faa"
    write_fasta(boot, resample_alignment(alignment, rep_seed))
    prefix = work / "fit"
    command = [
        executable, "-s", str(boot), "-te", fit["Fixed_input_tree"],
        "-m", fit["Model_selected"], "-T", "1", "-seed", str(rep_seed),
        "-keep-ident", "--prefix", str(prefix),
    ]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    log = work / "driver.log"
    log.write_text("COMMAND\n" + " ".join(command) + "\n\nSTDOUT\n" + result.stdout + "\nSTDERR\n" + result.stderr, encoding="utf-8")
    treefile = Path(str(prefix) + ".treefile")
    if result.returncode != 0 or not treefile.is_file():
        return component, scope, replicate, "FAILED", result_path, str(log)
    try:
        contrasts = []
        for floor in floors:
            for row in compute_contrasts(fit["Fixed_input_tree"], treefile, species_group, floor):
                row["Protein_branch_floor"] = floor
                contrasts.append(row)
        write_result(result_path, contrasts)
    except Exception as exc:
        return component, scope, replicate, "FAILED", result_path, f"{log}: {exc}"
    if not keep_work:
        shutil.rmtree(work)
    return component, scope, replicate, "PASS", result_path, ""


def floor_sensitivity(branch_rows, floors):
    output = []
    grouped_rows = defaultdict(list)
    for row in branch_rows:
        if row.get("Rate_callable") == "YES":
            grouped_rows[(row["Component"], row["Orthogroup"], row["Scope"])].append(row)
    for (component, og, scope), rows in sorted(grouped_rows.items()):
        for floor in floors:
            grouped = defaultdict(list)
            for row in rows:
                protein = float(row["Protein_branch_length"])
                if protein <= floor:
                    continue
                value = float(row["Log2_tree_scaled_relative_rate"])
                grouped[(row["Regime"], row["Branch_type"])].append(value)
                grouped[(row["Regime"], "ALL")].append(value)
            for name, left_regime, right_regime, branch_type in CONTRASTS:
                left_values = grouped.get((left_regime, branch_type), [])
                right_values = grouped.get((right_regime, branch_type), [])
                left, right = median(left_values), median(right_values)
                effect = left - right if left is not None and right is not None else None
                output.append({
                    "Component": component, "Orthogroup": og, "Scope": scope,
                    "Protein_branch_floor": floor, "Contrast": name,
                    "Cestoda_branches": len(left_values), "Trematoda_branches": len(right_values),
                    "Cestoda_median": fmt(left), "Trematoda_median": fmt(right),
                    "Effect": fmt(effect),
                    "Direction": "CESTODA_FASTER" if effect is not None and effect > 0 else ("TREMATODA_FASTER" if effect is not None and effect < 0 else "NA_OR_EQUAL"),
                })
    return output


def main():
    a = parse_args()
    if a.replicates < 1 or a.workers < 1:
        raise RuntimeError("Replicates and workers must be positive")
    scopes = [x.strip() for x in a.scopes.split(",") if x.strip()]
    floors = [float(x) for x in a.protein_branch_floors.split(",") if x.strip()]
    outdir = Path(a.output_dir).expanduser().resolve()
    prefix = Path(a.output_prefix).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    work_root = outdir / "bootstrap_work"
    result_root = outdir / "replicate_results"
    work_root.mkdir(exist_ok=True)
    result_root.mkdir(exist_ok=True)
    executable = resolve_iqtree(a.iqtree)

    meta = read_tsv(a.species_meta)
    species_group = {r["Species"]: r["Group"] for r in meta}
    fits = [r for r in read_tsv(a.model_fits) if r.get("Status") in {"PASS", "REUSED_COMPLETE"} and r.get("Scope") in scopes]
    expected = 4 * len(scopes)
    if len(fits) != expected:
        raise RuntimeError(f"Expected {expected} complete selected-scope fits; found {len(fits)}")
    if any(r.get("Model_selected") in {None, "", "NA"} for r in fits):
        raise RuntimeError("At least one selected fit lacks Model_selected")

    print("[1/4] Protein-branch floor sensitivity", file=sys.stderr, flush=True)
    observed_branch_rows = read_tsv(a.observed_branch_rates)
    floor_rows = floor_sensitivity(observed_branch_rows, floors)
    write_tsv(str(prefix) + "_branch_floor_sensitivity.tsv", floor_rows, [
        "Component", "Orthogroup", "Scope", "Protein_branch_floor", "Contrast",
        "Cestoda_branches", "Trematoda_branches", "Cestoda_median",
        "Trematoda_median", "Effect", "Direction",
    ])

    print(f"[2/4] Running {len(fits) * a.replicates} site-bootstrap fits with {a.workers} workers", file=sys.stderr, flush=True)
    tasks = [
        (fit, replicate, executable, species_group, work_root, result_root, a.seed, floors, a.keep_work)
        for fit in fits for replicate in range(1, a.replicates + 1)
    ]
    statuses = []
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        future_map = {pool.submit(run_replicate, task): task for task in tasks}
        done = 0
        for future in as_completed(future_map):
            component, scope, replicate, status, result_path, detail = future.result()
            statuses.append({
                "Component": component, "Scope": scope, "Replicate": replicate,
                "Status": status, "Result_file": str(result_path), "Detail": detail or "NA",
            })
            done += 1
            if done % max(1, min(20, len(tasks))) == 0 or done == len(tasks):
                print(f"  completed {done}/{len(tasks)}", file=sys.stderr, flush=True)

    print("[3/4] Combining replicates and percentile intervals", file=sys.stderr, flush=True)
    replicate_rows = []
    failures = []
    for status in sorted(statuses, key=lambda r: (r["Component"], r["Scope"], int(r["Replicate"]))):
        if status["Status"] == "FAILED":
            failures.append(status)
            continue
        for row in read_result(status["Result_file"]):
            replicate_rows.append({
                "Component": status["Component"], "Scope": status["Scope"],
                "Replicate": status["Replicate"],
                "Protein_branch_floor": row["Protein_branch_floor"],
                "Contrast": row["Contrast"],
                "Cestoda_median": row["Cestoda_median"], "Trematoda_median": row["Trematoda_median"],
                "Effect": row["Effect"], "Cestoda_branches": row["Cestoda_branches"],
                "Trematoda_branches": row["Trematoda_branches"],
            })
    write_tsv(str(prefix) + "_bootstrap_replicates.tsv", replicate_rows, [
        "Component", "Scope", "Replicate", "Protein_branch_floor", "Contrast", "Cestoda_median",
        "Trematoda_median", "Effect", "Cestoda_branches", "Trematoda_branches",
    ])
    write_tsv(str(prefix) + "_bootstrap_failures.tsv", failures, [
        "Component", "Scope", "Replicate", "Status", "Result_file", "Detail",
    ])

    observed_raw = {
        (r["Component"], r["Scope"], r["Contrast"]): float(r["Cestoda_minus_Trematoda"])
        for r in read_tsv(a.observed_contrasts)
        if r["Scope"] in scopes and r["Cestoda_minus_Trematoda"] != "NA"
    }
    observed = {
        (r["Component"], r["Scope"], float(r["Protein_branch_floor"]), r["Contrast"]): float(r["Effect"])
        for r in floor_rows
        if r["Scope"] in scopes and r["Effect"] != "NA"
    }
    for key, value in observed_raw.items():
        floor_zero = observed.get((key[0], key[1], 0.0, key[2]))
        if floor_zero is None or not math.isclose(value, floor_zero, rel_tol=1e-7, abs_tol=1e-8):
            raise RuntimeError(f"Observed floor-zero effect mismatch: {key}: {value} versus {floor_zero}")

    grouped = defaultdict(list)
    for row in replicate_rows:
        if row["Effect"] != "NA":
            grouped[(row["Component"], row["Scope"], float(row["Protein_branch_floor"]), row["Contrast"])].append(float(row["Effect"]))
    ci_rows = []
    expected_ci_keys = [
        (fit["Component"], fit["Scope"], floor, contrast[0])
        for fit in fits for floor in floors for contrast in CONTRASTS
    ]
    for key in sorted(expected_ci_keys):
        values = grouped.get(key, [])
        obs = observed.get(key)
        same = None
        if values and obs is not None and obs != 0:
            same = sum((x > 0) == (obs > 0) for x in values) / len(values)
        low = quantile(values, 0.025) if values else None
        high = quantile(values, 0.975) if values else None
        ci_rows.append({
            "Component": key[0], "Scope": key[1], "Protein_branch_floor": key[2],
            "Contrast": key[3], "Observed_effect": fmt(obs),
            "Bootstrap_replicates_requested": a.replicates,
            "Bootstrap_replicates_valid": len(values),
            "Bootstrap_replicates_missing": a.replicates - len(values),
            "Bootstrap_median": fmt(median(values)), "CI_2.5pct": fmt(low),
            "CI_97.5pct": fmt(high), "Direction_support": fmt(same),
            "CI_excludes_zero": "YES" if low is not None and high is not None and (low > 0 or high < 0) else "NO",
        })
    write_tsv(str(prefix) + "_bootstrap_ci.tsv", ci_rows, [
        "Component", "Scope", "Protein_branch_floor", "Contrast", "Observed_effect",
        "Bootstrap_replicates_requested", "Bootstrap_replicates_valid", "Bootstrap_replicates_missing",
        "Bootstrap_median", "CI_2.5pct", "CI_97.5pct", "Direction_support",
        "CI_excludes_zero",
    ])

    version_result = subprocess.run([executable, "-version"], capture_output=True, text=True, check=False)
    version_lines = (version_result.stdout or version_result.stderr).strip().splitlines()
    write_tsv(str(prefix) + "_analysis_parameters.tsv", [
        {"Parameter": "Bootstrap_unit", "Value": "aligned amino-acid columns sampled with replacement"},
        {"Parameter": "Topology", "Value": "fixed pruned 50-species tree (-te)"},
        {"Parameter": "Model", "Value": "component-specific PRIMARY best-BIC model, frozen across scopes and replicates"},
        {"Parameter": "Scopes", "Value": ",".join(scopes)},
        {"Parameter": "Replicates_per_dataset", "Value": a.replicates},
        {"Parameter": "Parallel_workers", "Value": a.workers},
        {"Parameter": "Random_seed", "Value": a.seed},
        {"Parameter": "IQTREE_version", "Value": version_lines[0] if version_lines else "UNKNOWN"},
        {"Parameter": "Protein_branch_floor_sensitivity", "Value": ",".join(str(x) for x in floors)},
        {"Parameter": "Bootstrap_floor_design", "Value": "each bootstrap tree is summarized independently at every protein-branch floor"},
        {"Parameter": "Inference_limit", "Value": "conditional on fixed topology/model; does not account for gene-tree or species-tree uncertainty"},
    ], ["Parameter", "Value"])

    requested = len(tasks)
    successful = sum(r["Status"] in {"PASS", "REUSED"} for r in statuses)
    expected_effects = requested * len(floors) * len(CONTRASTS)
    valid_effects = sum(row["Effect"] != "NA" for row in replicate_rows)
    status = "PASS" if successful == requested and not failures else "FAILED"
    run_rows = [
        {"Metric": "Datasets_bootstrapped", "Value": len(fits)},
        {"Metric": "Replicates_per_dataset", "Value": a.replicates},
        {"Metric": "Replicate_fits_requested", "Value": requested},
        {"Metric": "Replicate_fits_successful", "Value": successful},
        {"Metric": "Replicate_fits_failed", "Value": len(failures)},
        {"Metric": "Bootstrap_contrast_rows", "Value": len(replicate_rows)},
        {"Metric": "Bootstrap_effects_expected", "Value": expected_effects},
        {"Metric": "Bootstrap_effects_valid", "Value": valid_effects},
        {"Metric": "Bootstrap_effects_missing", "Value": expected_effects - valid_effects},
        {"Metric": "Bootstrap_CI_rows", "Value": len(ci_rows)},
        {"Metric": "Branch_floor_sensitivity_rows", "Value": len(floor_rows)},
        {"Metric": "Run_status", "Value": status},
    ]
    write_tsv(str(prefix) + "_run_qc.tsv", run_rows, ["Metric", "Value"])
    print("[4/4] Complete", file=sys.stderr, flush=True)
    for row in run_rows:
        print(f"{row['Metric']}\t{row['Value']}", file=sys.stderr)
    if status != "PASS":
        raise RuntimeError("Bootstrap failures detected; inspect failure table and retained work directories")


if __name__ == "__main__":
    main()
