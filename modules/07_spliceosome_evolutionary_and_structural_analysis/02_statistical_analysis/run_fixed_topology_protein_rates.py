#!/usr/bin/env python3
"""Estimate spliceosome-protein branch lengths on fixed species-tree topologies.

For each component, ModelFinder is run only on the PRIMARY data set.  The
selected BIC model is then frozen for NO_REVIEW, NO_FOCAL_LONG and STRICT so
that sensitivity results are not confounded by a change of substitution model.
"""

import argparse
import csv
import re
import shutil
import subprocess
import sys
from pathlib import Path

from audit_priority_spliceosome_gene_trees import leaves, parse_newick, read_fasta, read_tsv, write_tsv


SCOPE_ORDER = {"PRIMARY": 0, "NO_REVIEW": 1, "NO_FOCAL_LONG": 2, "STRICT": 3}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dataset-manifest", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--output-prefix", required=True)
    p.add_argument("--iqtree", default="auto", help="iqtree3, iqtree, or an explicit path")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--seed", type=int, default=20260914)
    p.add_argument("--force", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def resolve_iqtree(value):
    if value != "auto":
        found = shutil.which(value)
        if found:
            return found
        path = Path(value).expanduser()
        if path.is_file():
            return str(path.resolve())
        raise RuntimeError(f"IQ-TREE executable not found: {value}")
    for candidate in ("iqtree3", "iqtree"):
        found = shutil.which(candidate)
        if found:
            return found
    raise RuntimeError("Neither iqtree3 nor iqtree was found in PATH")


def parse_report(path):
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    patterns = [
        r"Best-fit model according to BIC:\s*([^\s]+)",
        r"Model of substitution:\s*([^\s]+)",
    ]
    model = "NA"
    for pattern in patterns:
        match = re.search(pattern, text, flags=re.I)
        if match:
            model = match.group(1).strip()
            break
    logl = "NA"
    for pattern in (
        r"Log-likelihood of the tree:\s*(-?[0-9.eE+]+)",
        r"BEST SCORE FOUND\s*:\s*(-?[0-9.eE+]+)",
    ):
        match = re.search(pattern, text, flags=re.I)
        if match:
            logl = match.group(1)
            break
    tree_length = "NA"
    match = re.search(
        r"Total tree length \(sum of branch lengths\):\s*([0-9.eE+\-]+)",
        text,
        flags=re.I,
    )
    if match:
        tree_length = match.group(1)
    return model, logl, tree_length


def validate_input(row):
    alignment = Path(row["Alignment_FASTA"]).expanduser()
    tree = Path(row["Pruned_species_tree"]).expanduser()
    if not alignment.is_file() or alignment.stat().st_size == 0:
        return False, f"missing alignment: {alignment}"
    if not tree.is_file() or tree.stat().st_size == 0:
        return False, f"missing tree: {tree}"
    seqs = read_fasta(alignment)
    if len(seqs) < 4:
        return False, f"fewer than four sequences: {len(seqs)}"
    lengths = {len(x) for x in seqs.values()}
    if len(lengths) != 1:
        return False, f"unequal alignment lengths: {sorted(lengths)}"
    tips = {n.name for n in leaves(parse_newick(tree.read_text(encoding="utf-8-sig").strip()))}
    if tips != set(seqs):
        return False, f"tree/alignment tips differ: tree_only={sorted(tips-set(seqs))};alignment_only={sorted(set(seqs)-tips)}"
    return True, "PASS"


def validate_output_tree(treefile, alignment):
    seqs = read_fasta(alignment)
    root = parse_newick(Path(treefile).read_text(encoding="utf-8-sig").strip())
    tips = [n.name for n in leaves(root)]
    if len(tips) != len(set(tips)):
        return False, "duplicate tips in IQ-TREE output"
    if set(tips) != set(seqs):
        return False, f"IQ-TREE output/alignment tips differ: tree_only={sorted(set(tips)-set(seqs))};alignment_only={sorted(set(seqs)-set(tips))}"
    if any(n.length < 0 for n in leaves(root)):
        return False, "negative terminal branch length"
    return True, "PASS"


def command_string(command):
    return " ".join('"'+x+'"' if any(c.isspace() for c in x) else x for x in command)


def main():
    a = parse_args()
    manifest_path = Path(a.dataset_manifest).expanduser().resolve()
    outdir = Path(a.output_dir).expanduser().resolve()
    prefix = Path(a.output_prefix).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    iqtree_dir = outdir / "iqtree_fixed_topology"
    iqtree_dir.mkdir(parents=True, exist_ok=True)
    executable = resolve_iqtree(a.iqtree)
    version_result = subprocess.run(
        [executable, "-version"], capture_output=True, text=True, check=False
    )
    version_text = (version_result.stdout or version_result.stderr).strip().splitlines()
    version = version_text[0] if version_text else "UNKNOWN"

    rows = [r for r in read_tsv(manifest_path) if r.get("Status") == "PASS"]
    rows.sort(key=lambda r: (r["Component"], SCOPE_ORDER.get(r["Scope"], 99)))
    components = sorted({r["Component"] for r in rows})
    if len(components) != 4:
        raise RuntimeError(f"Expected four components in dataset manifest; found {components}")
    for component in components:
        scopes = {r["Scope"] for r in rows if r["Component"] == component}
        missing = set(SCOPE_ORDER) - scopes
        if missing:
            raise RuntimeError(f"{component} is missing scopes: {sorted(missing)}")

    fit_rows = []
    optimization_rows = []
    failures = []
    chosen_models = {}
    print(f"[1/3] Fixed-topology fits for {len(rows)} component/scope data sets", file=sys.stderr, flush=True)
    for index, row in enumerate(rows, 1):
        component = row["Component"]
        scope = row["Scope"]
        orthogroup = row["Orthogroup"]
        alignment = Path(row["Alignment_FASTA"]).expanduser().resolve()
        tree = Path(row["Pruned_species_tree"]).expanduser().resolve()
        valid, detail = validate_input(row)
        run_dir = iqtree_dir / scope
        run_dir.mkdir(parents=True, exist_ok=True)
        run_prefix = run_dir / f"{component}.{orthogroup}.{scope}.fixed_species_tree"
        report = Path(str(run_prefix) + ".iqtree")
        treefile = Path(str(run_prefix) + ".treefile")
        logfile = Path(str(run_prefix) + ".driver.log")
        if not valid:
            failures.append({"Component": component, "Orthogroup": orthogroup, "Scope": scope, "Reason": "INPUT_QC_FAILED", "Detail": detail})
            continue

        if scope == "PRIMARY":
            model_requested = "MFP"
        else:
            model_requested = chosen_models.get(component)
            if not model_requested:
                failures.append({"Component": component, "Orthogroup": orthogroup, "Scope": scope, "Reason": "PRIMARY_MODEL_UNAVAILABLE", "Detail": "PRIMARY fit did not yield a reusable model"})
                continue

        command = [
            executable, "-s", str(alignment), "-te", str(tree),
            "-m", model_requested, "-T", str(a.threads),
            "-seed", str(a.seed), "-keep-ident", "--prefix", str(run_prefix),
        ]
        if a.force:
            command.append("-redo")
        status = "DRY_RUN"
        return_code = "NA"
        reused = "NO"
        if a.dry_run:
            logfile.write_text(command_string(command) + "\n", encoding="utf-8")
        elif report.is_file() and report.stat().st_size > 0 and treefile.is_file() and treefile.stat().st_size > 0 and not a.force:
            status = "REUSED_COMPLETE"
            return_code = 0
            reused = "YES"
        else:
            print(f"  [{index}/{len(rows)}] {component} {scope} model={model_requested}", file=sys.stderr, flush=True)
            result = subprocess.run(command, capture_output=True, text=True, check=False)
            logfile.write_text(
                "COMMAND\n" + command_string(command) + "\n\nSTDOUT\n" + result.stdout + "\nSTDERR\n" + result.stderr,
                encoding="utf-8",
            )
            return_code = result.returncode
            status = "PASS" if result.returncode == 0 else "IQTREE_FAILED"

        model_selected = logl = tree_length = "NA"
        if status in {"PASS", "REUSED_COMPLETE"}:
            if not report.is_file() or not treefile.is_file():
                status = "MISSING_OUTPUT"
            else:
                model_selected, logl, tree_length = parse_report(report)
                ok_tree, tree_detail = validate_output_tree(treefile, alignment)
                if not ok_tree:
                    status = "OUTPUT_TREE_QC_FAILED"
                    failures.append({"Component": component, "Orthogroup": orthogroup, "Scope": scope, "Reason": status, "Detail": tree_detail})
                elif model_selected == "NA":
                    status = "MODEL_PARSE_FAILED"
        if scope == "PRIMARY" and status in {"PASS", "REUSED_COMPLETE"} and model_selected != "NA":
            chosen_models[component] = model_selected
        if status not in {"PASS", "REUSED_COMPLETE", "DRY_RUN"}:
            failures.append({"Component": component, "Orthogroup": orthogroup, "Scope": scope, "Reason": status, "Detail": str(logfile)})

        optimization_rows.append({
            "Component": component, "Orthogroup": orthogroup, "Scope": scope,
            "Model_requested": model_requested, "Command": command_string(command),
            "Return_code": return_code, "Reused_complete_output": reused,
            "Driver_log": str(logfile), "Status": status,
        })
        fit_rows.append({
            "Component": component, "Orthogroup": orthogroup, "Scope": scope,
            "Sequences": row["Sequences"], "Alignment_columns": row["Final_alignment_columns"],
            "Cestoda": row["Cestoda"], "Trematoda": row["Trematoda"],
            "Model_requested": model_requested, "Model_selected": model_selected,
            "Log_likelihood": logl, "Total_tree_length": tree_length,
            "Alignment_FASTA": str(alignment), "Fixed_input_tree": str(tree),
            "Optimized_tree": str(treefile), "IQTREE_report": str(report),
            "Status": status,
        })

    print("[2/3] Writing model-fit and run-QC tables", file=sys.stderr, flush=True)
    write_tsv(str(prefix) + "_model_fits.tsv", fit_rows, [
        "Component", "Orthogroup", "Scope", "Sequences", "Alignment_columns",
        "Cestoda", "Trematoda", "Model_requested", "Model_selected",
        "Log_likelihood", "Total_tree_length", "Alignment_FASTA",
        "Fixed_input_tree", "Optimized_tree", "IQTREE_report", "Status",
    ])
    write_tsv(str(prefix) + "_optimization_runs.tsv", optimization_rows, [
        "Component", "Orthogroup", "Scope", "Model_requested", "Command",
        "Return_code", "Reused_complete_output", "Driver_log", "Status",
    ])
    write_tsv(str(prefix) + "_failures.tsv", failures, [
        "Component", "Orthogroup", "Scope", "Reason", "Detail",
    ])
    write_tsv(str(prefix) + "_analysis_parameters.tsv", [
        {"Parameter": "IQTREE_executable", "Value": executable},
        {"Parameter": "IQTREE_version", "Value": version},
        {"Parameter": "Topology", "Value": "fixed pruned 50-species tree (-te); branch lengths optimized"},
        {"Parameter": "PRIMARY_model", "Value": "ModelFinder Plus; best BIC model"},
        {"Parameter": "Sensitivity_models", "Value": "reuse the component-specific PRIMARY best-BIC model"},
        {"Parameter": "Identical_sequences", "Value": "retained (-keep-ident)"},
        {"Parameter": "Threads_per_fit", "Value": a.threads},
        {"Parameter": "Random_seed", "Value": a.seed},
    ], ["Parameter", "Value"])

    acceptable = {"PASS", "REUSED_COMPLETE"}
    complete = sum(r["Status"] in acceptable for r in fit_rows)
    dry = sum(r["Status"] == "DRY_RUN" for r in fit_rows)
    failed = len(rows) - complete - dry
    if a.dry_run:
        run_status = "DRY_RUN"
    else:
        run_status = "PASS" if complete == len(rows) and not failures else "FAILED"
    run_rows = [
        {"Metric": "Components", "Value": len(components)},
        {"Metric": "Datasets_requested", "Value": len(rows)},
        {"Metric": "Fits_complete", "Value": complete},
        {"Metric": "Fits_dry_run", "Value": dry},
        {"Metric": "Fits_failed_or_missing", "Value": failed},
        {"Metric": "Primary_models_selected", "Value": len(chosen_models)},
        {"Metric": "Failure_rows", "Value": len(failures)},
        {"Metric": "Run_status", "Value": run_status},
    ]
    write_tsv(str(prefix) + "_run_qc.tsv", run_rows, ["Metric", "Value"])
    print("[3/3] Complete", file=sys.stderr, flush=True)
    for row in run_rows:
        print(f"{row['Metric']}\t{row['Value']}", file=sys.stderr)
    if run_status == "FAILED":
        raise RuntimeError("One or more fixed-topology fits failed; inspect failures and driver logs")


if __name__ == "__main__":
    main()
