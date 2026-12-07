#!/usr/bin/env python3
"""Fit nested six-state intron-length CTMC models.

F0: one shared non-reversible Q for A,S,34,M,73,L.
F1: F0 plus overall Cestoda and Trematoda rate multipliers.
F2: F1 plus shared destination effects for Trematoda ->34,
    Cestoda ->34, and Cestoda ->73.
F3: F2 plus Cestoda source-specific deviations for A/S/34/M ->73;
    L ->73 is the reference source for the common Cestoda ->73 effect.
FSYM: symmetric lineage parameterization with separate destination effects
    into 34 and 73, and source effects out of 34 and 73, in BOTH focal
    lineages. FSYM and F3 are non-nested; compare them by AIC/BIC, not LRT.

All likelihoods are conditioned on the discovery event that not all extant
tips are in state A.  P permits all present states; ? permits all states.
"""

import argparse
import csv
import math
import os
import sys
import time

import benchmark_fine_state_ctmc as fine
import fit_branch_regime_ctmc as core


MODELS = ("F0", "F1", "F2", "F3", "FSYM")
OVERALL_EFFECTS = (
    "log_cest_overall_multiplier",
    "log_trem_overall_multiplier",
)
DESTINATION_EFFECTS = (
    "log_trem_to_34_multiplier",
    "log_cest_to_34_multiplier",
    "log_cest_to_73_multiplier",
)
SOURCE_DEVIATIONS = (
    "log_cest_A_to_73_deviation",
    "log_cest_S_to_73_deviation",
    "log_cest_34_to_73_deviation",
    "log_cest_M_to_73_deviation",
)
SYMMETRIC_DESTINATIONS = (
    "log_trem_to_34_multiplier", "log_trem_to_73_multiplier",
    "log_cest_to_34_multiplier", "log_cest_to_73_multiplier",
)
SYMMETRIC_EXITS = (
    "log_trem_from_34_multiplier", "log_trem_from_73_multiplier",
    "log_cest_from_34_multiplier", "log_cest_from_73_multiplier",
)


def parse_args():
    parser = argparse.ArgumentParser(description="Fit six-state nested CTMC models.")
    parser.add_argument("--patterns", required=True)
    parser.add_argument("--tip-order", required=True)
    parser.add_argument("--branch-regimes", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--models", default="F0,F1,F2,F3")
    parser.add_argument("--device", default="auto")
    parser.add_argument("--chunk-size", type=int, default=20000)
    parser.add_argument("--maxiter", type=int, default=300)
    parser.add_argument("--n-starts", type=int, default=1)
    parser.add_argument("--random-seed", type=int, default=20260824)
    parser.add_argument("--start-jitter", type=float, default=0.25)
    parser.add_argument("--ftol", type=float, default=1e-10)
    parser.add_argument("--gtol", type=float, default=1e-6)
    parser.add_argument("--maxls", type=int, default=50)
    parser.add_argument("--report-every", type=int, default=1)
    parser.add_argument("--base-log-lower", type=float, default=-12.0)
    parser.add_argument("--base-log-upper", type=float, default=8.0)
    parser.add_argument("--tree-scale-log-lower", type=float, default=-8.0)
    parser.add_argument("--tree-scale-log-upper", type=float, default=5.0)
    parser.add_argument("--effect-log-lower", type=float, default=-8.0)
    parser.add_argument("--effect-log-upper", type=float, default=8.0)
    parser.add_argument("--initial-parameters", default=None)
    parser.add_argument("--max-patterns", type=int, default=None,
                        help="Testing only: fit the first N compressed patterns.")
    args = parser.parse_args()
    args.models = [x.strip().upper() for x in args.models.split(",") if x.strip()]
    bad = [x for x in args.models if x not in MODELS]
    if bad or not args.models:
        parser.error("Invalid or empty model list: {}".format(",".join(bad)))
    if args.chunk_size <= 0 or args.maxiter <= 0 or args.n_starts <= 0:
        parser.error("chunk-size, maxiter and n-starts must be positive")
    if args.max_patterns is not None and args.max_patterns <= 0:
        parser.error("--max-patterns must be positive")
    for low, high, label in (
        (args.base_log_lower, args.base_log_upper, "base"),
        (args.tree_scale_log_lower, args.tree_scale_log_upper, "tree-scale"),
        (args.effect_log_lower, args.effect_log_upper, "effect"),
    ):
        if low >= high:
            parser.error("Invalid {} bounds".format(label))
    return args


def parameter_names(model):
    names = ["log_base_" + name for name in fine.BASE_FREE] + ["log_tree_scale"]
    if model in {"F1", "F2", "F3", "FSYM"}:
        names += list(OVERALL_EFFECTS)
    if model in {"F2", "F3"}:
        names += list(DESTINATION_EFFECTS)
    if model == "F3":
        names += list(SOURCE_DEVIATIONS)
    if model == "FSYM":
        names += list(SYMMETRIC_DESTINATIONS) + list(SYMMETRIC_EXITS)
    return names


def parameter_bounds(model, args):
    bounds = [(args.base_log_lower, args.base_log_upper)] * len(fine.BASE_FREE)
    bounds.append((args.tree_scale_log_lower, args.tree_scale_log_upper))
    bounds += [(args.effect_log_lower, args.effect_log_upper)] * (
        len(parameter_names(model)) - len(bounds)
    )
    return bounds


class FineRegimeLikelihood(fine.FineStateLikelihood):
    def __init__(self, model, codes, weights, species, tree, np, torch, device,
                 chunk_size, report_every):
        super().__init__(codes, weights, species, tree, np, torch, device,
                         chunk_size, report_every)
        self.model = model
        self.names = parameter_names(model)
        self.name_index = {name: i for i, name in enumerate(self.names)}

    def build_qs(self, theta):
        torch = self.torch
        zero = theta.new_zeros(())
        raw_rates = {}
        for name, unused_i, unused_j in fine.OFFDIAGONAL:
            log_value = zero if name == fine.REFERENCE_RATE else self.param(
                theta, "log_base_" + name
            )
            raw_rates[name] = torch.exp(log_value)
        q_raw = self.make_q_from_rates(raw_rates)
        pi = self.stationary(q_raw)
        mean_rate = -(pi * torch.diagonal(q_raw)).sum()
        q0 = q_raw / mean_rate
        normalized = {name: q0[i, j] for name, i, j in fine.OFFDIAGONAL}

        to_34 = ("A_to_34", "S_to_34", "M_to_34", "73_to_34", "L_to_34")
        to_73 = ("A_to_73", "S_to_73", "34_to_73", "M_to_73", "L_to_73")
        source_deviation = {
            "A_to_73": "log_cest_A_to_73_deviation",
            "S_to_73": "log_cest_S_to_73_deviation",
            "34_to_73": "log_cest_34_to_73_deviation",
            "M_to_73": "log_cest_M_to_73_deviation",
        }

        def regime_q(regime):
            rates = dict(normalized)
            if self.model == "FSYM" and regime in {"CESTODA", "TREMATODA"}:
                prefix = "cest" if regime == "CESTODA" else "trem"
                for rate_name, i, j in fine.OFFDIAGONAL:
                    destination_factor = zero
                    source_factor = zero
                    if j in (2, 4):
                        destination_factor = self.param(
                            theta, "log_{}_to_{}_multiplier".format(
                                prefix, fine.STATE_NAMES[j]
                            )
                        )
                    if i in (2, 4):
                        source_factor = self.param(
                            theta, "log_{}_from_{}_multiplier".format(
                                prefix, fine.STATE_NAMES[i]
                            )
                        )
                    rates[rate_name] = rates[rate_name] * torch.exp(
                        destination_factor + source_factor
                    )
            if self.model in {"F2", "F3"}:
                if regime == "TREMATODA":
                    factor = torch.exp(self.param(theta, "log_trem_to_34_multiplier"))
                    for rate_name in to_34:
                        rates[rate_name] = rates[rate_name] * factor
                elif regime == "CESTODA":
                    factor34 = torch.exp(self.param(theta, "log_cest_to_34_multiplier"))
                    for rate_name in to_34:
                        rates[rate_name] = rates[rate_name] * factor34
                    factor73 = torch.exp(self.param(theta, "log_cest_to_73_multiplier"))
                    for rate_name in to_73:
                        value = rates[rate_name] * factor73
                        if self.model == "F3" and rate_name in source_deviation:
                            value = value * torch.exp(
                                self.param(theta, source_deviation[rate_name])
                            )
                        rates[rate_name] = value
            q = self.make_q_from_rates(rates)
            if self.model in {"F1", "F2", "F3", "FSYM"}:
                if regime == "CESTODA":
                    q = q * torch.exp(self.param(theta, "log_cest_overall_multiplier"))
                elif regime == "TREMATODA":
                    q = q * torch.exp(self.param(theta, "log_trem_overall_multiplier"))
            return q

        qs = {
            "BACKGROUND": q0,
            "CESTODA": q0 if self.model == "F0" else regime_q("CESTODA"),
            "TREMATODA": q0 if self.model == "F0" else regime_q("TREMATODA"),
        }
        root_pi = self.stationary(q0)
        tree_scale = torch.exp(self.param(theta, "log_tree_scale"))
        return qs, root_pi, tree_scale


def load_initial_parameters(path):
    if not path:
        return {}
    fields, rows = core.read_tsv(path)
    core.require_columns(path, fields, ["Model", "Parameter", "Estimate_log"])
    result = {}
    for row in rows:
        if row.get("Parameter_type", "FREE") != "FREE":
            continue
        try:
            value = float(row["Estimate_log"])
        except ValueError:
            continue
        result.setdefault(row["Model"], {})[row["Parameter"]] = value
    return result


def initial_vector(model, warm_results, file_initial, np):
    names = parameter_names(model)
    values = np.zeros(len(names), dtype=float)
    sources = []
    for i, name in enumerate(names):
        value = None
        source = "ZERO_DEFAULT"
        if model in file_initial and name in file_initial[model]:
            value = file_initial[model][name]
            source = "INITIAL_PARAMETER_FILE"
        elif model == "FSYM" and "F3" in file_initial and name in file_initial["F3"]:
            value = file_initial["F3"][name]
            source = "INITIAL_F3_SHARED_PARAMETER"
        else:
            for previous in reversed(MODELS[: MODELS.index(model)]):
                if previous in warm_results:
                    previous_map = dict(zip(parameter_names(previous), warm_results[previous]["x"]))
                    if name in previous_map:
                        value = previous_map[name]
                        source = "WARM_START_{}".format(previous)
                        break
        if value is not None:
            values[i] = value
        sources.append(source)
    return values, sources


def main():
    args = parse_args()
    core.ensure_parent(args.out_prefix)
    np, scipy, minimize, chi2, torch = core.require_dependencies()
    device = core.select_device(args.device, torch)
    species, unused_groups = core.load_tip_order(args.tip_order)
    codes, weights, unused_pattern_ids = core.load_patterns(
        args.patterns, len(species), np, args.max_patterns
    )
    tree = core.load_tree_edges(args.branch_regimes, species)
    pattern_count = len(weights)
    site_count = int(round(float(weights.sum())))
    testing_mode = args.max_patterns is not None
    print("Loaded {:,} patterns representing {:,} sites; {} species, {} edges; device={}.".format(
        pattern_count, site_count, len(species), tree["edge_count"], device), flush=True)
    if testing_mode:
        print("WARNING: --max-patterns is active; results are testing only.", flush=True)

    file_initial = load_initial_parameters(args.initial_parameters)
    rng = np.random.default_rng(args.random_seed)
    warm_results = {}
    optimization_rows = []
    fit_rows = []
    parameter_rows = []
    rate_rows = []

    for model in args.models:
        names = parameter_names(model)
        bounds = parameter_bounds(model, args)
        base_start, start_sources = initial_vector(model, warm_results, file_initial, np)
        base_start = np.asarray([
            min(max(value, low), high)
            for value, (low, high) in zip(base_start, bounds)
        ], dtype=float)
        starts = [base_start]
        for unused in range(1, args.n_starts):
            jittered = base_start + rng.normal(0.0, args.start_jitter, size=len(base_start))
            jittered = np.asarray([
                min(max(value, low), high)
                for value, (low, high) in zip(jittered, bounds)
            ], dtype=float)
            starts.append(jittered)

        best = None
        for start_index, x0 in enumerate(starts, 1):
            print("Starting {} optimization {}/{} ({} parameters).".format(
                model, start_index, len(starts), len(names)), flush=True)
            objective = FineRegimeLikelihood(
                model, codes, weights, species, tree, np, torch, device,
                args.chunk_size, args.report_every
            )
            wall_start = time.time()
            result = minimize(
                objective, x0, method="L-BFGS-B", jac=True, bounds=bounds,
                options={"maxiter": args.maxiter, "ftol": args.ftol,
                         "gtol": args.gtol, "maxls": args.maxls, "maxcor": 30},
            )
            wall_seconds = time.time() - wall_start
            optimization_rows.append({
                "Model": model, "Start": start_index,
                "Success": "YES" if result.success else "NO",
                "Status_code": result.status,
                "Message": str(result.message).replace("\t", " ").replace("\n", " "),
                "Conditional_logL": "{:.10f}".format(-float(result.fun) * site_count),
                "Iterations": int(result.nit),
                "Function_gradient_evaluations": int(result.nfev),
                "Max_abs_gradient": "{:.10g}".format(abs(result.jac).max()),
                "Wall_seconds": "{:.3f}".format(wall_seconds),
            })
            if best is None or result.fun < best.fun:
                best = result
            print("Finished {} start {}: logL={:.6f}, success={}, message={}".format(
                model, start_index, -float(result.fun) * site_count,
                result.success, result.message), flush=True)

        objective = FineRegimeLikelihood(
            model, codes, weights, species, tree, np, torch, device,
            args.chunk_size, report_every=0
        )
        diagnostics = objective.evaluate(best.x)
        logl = diagnostics["conditional_logL"]
        k = len(names)
        aic = 2 * k - 2 * logl
        bic = math.log(site_count) * k - 2 * logl
        warm_results[model] = {"x": np.asarray(best.x), "result": best,
                               "diagnostics": diagnostics, "k": k,
                               "AIC": aic, "BIC": bic}
        fit_rows.append({
            "Model": model, "Free_parameters": k, "Patterns": pattern_count,
            "Sites": site_count, "Conditional_logL": "{:.10f}".format(logl),
            "Raw_logL": "{:.10f}".format(diagnostics["raw_logL"]),
            "Pr_all_tips_A": "{:.12g}".format(diagnostics["p_all_A"]),
            "Ascertainment_log_correction": "{:.10f}".format(
                -site_count * math.log1p(-diagnostics["p_all_A"])),
            "AIC": "{:.10f}".format(aic), "BIC": "{:.10f}".format(bic),
            "Tree_scale": "{:.12g}".format(diagnostics["tree_scale"]),
            "Root_pi_A": "{:.12g}".format(diagnostics["root_pi"][0]),
            "Root_pi_S": "{:.12g}".format(diagnostics["root_pi"][1]),
            "Root_pi_34": "{:.12g}".format(diagnostics["root_pi"][2]),
            "Root_pi_M": "{:.12g}".format(diagnostics["root_pi"][3]),
            "Root_pi_73": "{:.12g}".format(diagnostics["root_pi"][4]),
            "Root_pi_L": "{:.12g}".format(diagnostics["root_pi"][5]),
            "Optimizer_success": "YES" if best.success else "NO",
            "Optimizer_message": str(best.message).replace("\t", " ").replace("\n", " "),
            "Iterations": int(best.nit), "Evaluations": int(best.nfev),
            "Max_abs_gradient": "{:.10g}".format(abs(best.jac).max()),
        })
        bound_map = dict(zip(names, bounds))
        for name, estimate, source in zip(names, best.x, start_sources):
            low, high = bound_map[name]
            parameter_rows.append({
                "Model": model, "Parameter": name, "Parameter_type": "FREE",
                "Estimate_log": "{:.12g}".format(estimate),
                "Estimate_exp": "{:.12g}".format(math.exp(estimate)),
                "Initial_source": source,
                "At_lower_bound": "YES" if abs(estimate - low) < 1e-5 else "NO",
                "At_upper_bound": "YES" if abs(estimate - high) < 1e-5 else "NO",
            })
        parameter_rows.append({
            "Model": model, "Parameter": "fixed_reference_raw_" + fine.REFERENCE_RATE,
            "Parameter_type": "FIXED", "Estimate_log": "0", "Estimate_exp": "1",
            "Initial_source": "IDENTIFIABILITY_REFERENCE",
            "At_lower_bound": "NO", "At_upper_bound": "NO",
        })
        for regime in ("BACKGROUND", "CESTODA", "TREMATODA"):
            q = diagnostics["Q"][regime]
            for rate_name, i, j in fine.OFFDIAGONAL:
                rate_rows.append({
                    "Model": model, "Regime": regime,
                    "From_state": fine.STATE_NAMES[i], "To_state": fine.STATE_NAMES[j],
                    "Transition": rate_name,
                    "Q_rate_per_relative_branch": "{:.12g}".format(q[i, j]),
                    "Effective_rate_with_tree_scale": "{:.12g}".format(
                        q[i, j] * diagnostics["tree_scale"]),
                })

        core.write_tsv(args.out_prefix + "_optimization_runs.tsv",
                       ["Model", "Start", "Success", "Status_code", "Message",
                        "Conditional_logL", "Iterations", "Function_gradient_evaluations",
                        "Max_abs_gradient", "Wall_seconds"], optimization_rows)
        core.write_tsv(args.out_prefix + "_model_fits.tsv",
                       ["Model", "Free_parameters", "Patterns", "Sites",
                        "Conditional_logL", "Raw_logL", "Pr_all_tips_A",
                        "Ascertainment_log_correction", "AIC", "BIC", "Tree_scale",
                        "Root_pi_A", "Root_pi_S", "Root_pi_34", "Root_pi_M",
                        "Root_pi_73", "Root_pi_L", "Optimizer_success",
                        "Optimizer_message", "Iterations", "Evaluations",
                        "Max_abs_gradient"], fit_rows)
        core.write_tsv(args.out_prefix + "_parameter_estimates.tsv",
                       ["Model", "Parameter", "Parameter_type", "Estimate_log",
                        "Estimate_exp", "Initial_source", "At_lower_bound",
                        "At_upper_bound"], parameter_rows)
        core.write_tsv(args.out_prefix + "_rate_matrices.tsv",
                       ["Model", "Regime", "From_state", "To_state", "Transition",
                        "Q_rate_per_relative_branch", "Effective_rate_with_tree_scale"],
                       rate_rows)

    comparisons = []
    for null_model, alt_model in (("F0", "F1"), ("F1", "F2"),
                                  ("F2", "F3"), ("F0", "F3")):
        if null_model not in warm_results or alt_model not in warm_results:
            continue
        null = warm_results[null_model]
        alt = warm_results[alt_model]
        statistic = max(0.0, 2 * (alt["diagnostics"]["conditional_logL"] -
                                  null["diagnostics"]["conditional_logL"]))
        df = alt["k"] - null["k"]
        comparisons.append({
            "Null_model": null_model, "Alternative_model": alt_model, "DF": df,
            "Two_delta_logL": "{:.10f}".format(statistic),
            "Asymptotic_chi_square_P": "{:.12g}".format(float(chi2.sf(statistic, df))),
            "Delta_AIC_alt_minus_null": "{:.10f}".format(alt["AIC"] - null["AIC"]),
            "Delta_BIC_alt_minus_null": "{:.10f}".format(alt["BIC"] - null["BIC"]),
            "Interpretation_note": "Confirm the key source-effect comparison by parametric bootstrap.",
        })
    core.write_tsv(args.out_prefix + "_model_comparisons.tsv",
                   ["Null_model", "Alternative_model", "DF", "Two_delta_logL",
                    "Asymptotic_chi_square_P", "Delta_AIC_alt_minus_null",
                    "Delta_BIC_alt_minus_null", "Interpretation_note"], comparisons)

    best_aic = min(warm_results, key=lambda m: warm_results[m]["AIC"])
    best_bic = min(warm_results, key=lambda m: warm_results[m]["BIC"])
    all_converged = all(x["result"].success for x in warm_results.values())
    status = "TESTING_ONLY" if testing_mode else (
        "PASS" if all_converged else "WARNING_NONCONVERGED")
    qc_rows = [
        {"Metric": "Run_status", "Value": status},
        {"Metric": "Patterns_file", "Value": os.path.abspath(args.patterns)},
        {"Metric": "Tip_order_file", "Value": os.path.abspath(args.tip_order)},
        {"Metric": "Branch_regimes_file", "Value": os.path.abspath(args.branch_regimes)},
        {"Metric": "Models", "Value": ",".join(args.models)},
        {"Metric": "States", "Value": ",".join(fine.STATE_NAMES)},
        {"Metric": "Patterns_used", "Value": pattern_count},
        {"Metric": "Sites_represented", "Value": site_count},
        {"Metric": "Species_count", "Value": len(species)},
        {"Metric": "Tree_edges", "Value": tree["edge_count"]},
        {"Metric": "Device", "Value": str(device)},
        {"Metric": "Torch_version", "Value": torch.__version__},
        {"Metric": "NumPy_version", "Value": np.__version__},
        {"Metric": "SciPy_version", "Value": scipy.__version__},
        {"Metric": "Chunk_size", "Value": args.chunk_size},
        {"Metric": "Base_log_bounds", "Value": "{},{}".format(args.base_log_lower, args.base_log_upper)},
        {"Metric": "Effect_log_bounds", "Value": "{},{}".format(args.effect_log_lower, args.effect_log_upper)},
        {"Metric": "Testing_max_patterns", "Value": args.max_patterns if testing_mode else "NONE"},
        {"Metric": "Ascertainment_condition", "Value": "not all {} tips are A".format(len(species))},
        {"Metric": "Best_AIC_model", "Value": best_aic},
        {"Metric": "Best_BIC_model", "Value": best_bic},
        {"Metric": "All_requested_models_completed", "Value": "YES"},
        {"Metric": "All_optimizers_converged", "Value": "YES" if all_converged else "NO"},
    ]
    core.write_tsv(args.out_prefix + "_run_qc.tsv", ["Metric", "Value"], qc_rows)
    print("{}: completed {}. Best AIC={}, best BIC={}.".format(
        status, ",".join(args.models), best_aic, best_bic), flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write("ERROR: {}\n".format(exc))
        sys.exit(1)
