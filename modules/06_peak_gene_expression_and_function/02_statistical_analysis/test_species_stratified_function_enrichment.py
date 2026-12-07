#!/usr/bin/env python3
"""Species-stratified enrichment of peak-intron gene functions.

For every Peak_test x functional database x term, this script combines the
species-specific 2x2 tables with a Cochran-Mantel-Haenszel (CMH) test.  It does
not pool genes across species.  The common effect is reported as the
Mantel-Haenszel odds ratio with a Robins-Breslow-Greenland confidence interval.

Input term counts are produced by build_comparable_function_matrices.py.  A
term absent from a species is treated as zero hits in that species, provided
that its database-specific universe passed QC.  Multiple-testing correction is
performed separately within each Peak_test x Database family.

Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
from collections import Counter, defaultdict
from pathlib import Path


Z975 = 1.959963984540054
EPS = 1e-14


def parse_args():
    p = argparse.ArgumentParser(
        description="Run species-stratified CMH enrichment for peak-intron genes."
    )
    p.add_argument(
        "--term-counts", required=True,
        help="All_species_peak_function_comparable_term_counts_by_species.tsv",
    )
    p.add_argument(
        "--universe-decisions", required=True,
        help="All_species_peak_function_comparable_universe_decisions.tsv",
    )
    p.add_argument(
        "--output-prefix", default="All_species_peak_function_enrichment",
    )
    p.add_argument("--min-species", type=int, default=3)
    p.add_argument("--min-total-hits", type=int, default=10)
    p.add_argument("--strict-min-species", type=int, default=5)
    p.add_argument("--strict-min-total-hits", type=int, default=20)
    p.add_argument("--fdr", type=float, default=0.05)
    p.add_argument("--robust-direction-fraction", type=float, default=0.70)
    p.add_argument("--robust-min-enriched-or", type=float, default=1.25)
    p.add_argument("--robust-max-depleted-or", type=float, default=0.80)
    return p.parse_args()


def fmt(x):
    if x is None or not math.isfinite(x):
        if x == math.inf:
            return "Inf"
        if x == -math.inf:
            return "-Inf"
        return "NA"
    return f"{x:.10g}"


def write_tsv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def open_gzip_writer(path, fields):
    handle = gzip.open(path, "wt", encoding="utf-8", newline="")
    writer = csv.DictWriter(
        handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    return handle, writer


def gammaincc(a, x):
    """Regularized upper incomplete gamma Q(a, x), Numerical Recipes form."""
    if a <= 0 or x < 0:
        return math.nan
    if x == 0:
        return 1.0
    gln = math.lgamma(a)
    if x < a + 1.0:
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(10000):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) <= abs(total) * 3e-14:
                break
        p = total * math.exp(-x + a * math.log(x) - gln)
        return min(1.0, max(0.0, 1.0 - p))
    b = x + 1.0 - a
    c = 1.0 / 1e-300
    d = 1.0 / b
    h = d
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1e-300:
            d = 1e-300
        c = b + an / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) <= 3e-14:
            break
    q = math.exp(-x + a * math.log(x) - gln) * h
    return min(1.0, max(0.0, q))


def chi2_sf(x, df):
    if x is None or not math.isfinite(x) or x < 0 or df <= 0:
        return math.nan
    return gammaincc(0.5 * df, 0.5 * x)


def bh_adjust(rows, p_field="CMH_P", q_field="BH_FDR"):
    valid = [(i, r[p_field]) for i, r in enumerate(rows)
             if isinstance(r[p_field], float) and math.isfinite(r[p_field])]
    valid.sort(key=lambda z: z[1])
    m = len(valid)
    q_prev = 1.0
    for rank0 in range(m - 1, -1, -1):
        i, p = valid[rank0]
        rank = rank0 + 1
        q_prev = min(q_prev, p * m / rank)
        rows[i][q_field] = min(1.0, q_prev)
    for r in rows:
        r.setdefault(q_field, math.nan)


def load_universes(path):
    universes = {}
    all_species = defaultdict(list)
    conflicts = []
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        required = {
            "Peak_test", "Species", "Group", "Database", "Target_universe_n",
            "Control_universe_n", "Universe_QC_status",
        }
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Universe table missing columns: {sorted(missing)}")
        for line_no, r in enumerate(reader, 2):
            if r["Universe_QC_status"].strip() != "PASS":
                continue
            key = (r["Peak_test"].strip(), r["Species"].strip(), r["Database"].strip())
            if key in universes:
                conflicts.append(("DUPLICATE_UNIVERSE_KEY", line_no, key, "duplicate"))
                continue
            try:
                tu = int(r["Target_universe_n"])
                cu = int(r["Control_universe_n"])
            except ValueError:
                conflicts.append(("INVALID_UNIVERSE_COUNT", line_no, key, "non-integer"))
                continue
            if tu <= 0 or cu <= 0:
                conflicts.append(("NONPOSITIVE_UNIVERSE", line_no, key, f"{tu},{cu}"))
                continue
            universes[key] = (r["Group"].strip(), tu, cu)
            all_species[(key[0], key[2])].append(key[1])
    for key in all_species:
        all_species[key] = sorted(set(all_species[key]))
    return universes, all_species, conflicts


def canonicalize_term(database, term):
    """Collapse duplicate KEGG reference/species-independent pathway aliases."""
    if database == "KEGG_PATHWAY":
        match = re.fullmatch(r"(?:map|ko)(\d{5})", term, flags=re.IGNORECASE)
        if match:
            return "map" + match.group(1)
    return term


def load_term_counts(path, universes):
    terms = defaultdict(dict)
    aliases = defaultdict(set)
    conflicts = []
    input_rows = 0
    canonical_duplicate_rows = 0
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        required = {
            "Peak_test", "Species", "Group", "Database", "Term",
            "Target_universe_n", "Target_term_n", "Control_universe_n",
            "Control_term_n",
        }
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Term-count table missing columns: {sorted(missing)}")
        for line_no, r in enumerate(reader, 2):
            input_rows += 1
            peak = r["Peak_test"].strip()
            species = r["Species"].strip()
            database = r["Database"].strip()
            original_term = r["Term"].strip()
            term = canonicalize_term(database, original_term)
            ukey = (peak, species, database)
            tkey = (peak, database, term)
            if ukey not in universes:
                conflicts.append(("TERM_WITHOUT_PASS_UNIVERSE", line_no, ukey, term))
                continue
            try:
                tu = int(r["Target_universe_n"])
                a = int(r["Target_term_n"])
                cu = int(r["Control_universe_n"])
                c = int(r["Control_term_n"])
            except ValueError:
                conflicts.append(("INVALID_TERM_COUNT", line_no, ukey, term))
                continue
            group, exp_tu, exp_cu = universes[ukey]
            if tu != exp_tu or cu != exp_cu:
                conflicts.append(("UNIVERSE_COUNT_MISMATCH", line_no, ukey, term))
                continue
            if not term or min(a, c) < 0 or a > tu or c > cu or a + c == 0:
                conflicts.append(("INVALID_2X2_COUNTS", line_no, ukey, term))
                continue
            aliases[tkey].add(original_term)
            if species in terms[tkey]:
                previous = terms[tkey][species]
                current = (group, a, tu, c, cu)
                if previous == current and database == "KEGG_PATHWAY":
                    canonical_duplicate_rows += 1
                    continue
                conflicts.append(("DUPLICATE_TERM_SPECIES", line_no, ukey, term))
                continue
            terms[tkey][species] = (group, a, tu, c, cu)
    return terms, aliases, input_rows, canonical_duplicate_rows, conflicts


def cmh_statistics(strata):
    """Return CMH, MH common OR/CI, and Woolf heterogeneity statistics."""
    sum_ae = 0.0
    sum_var = 0.0
    rsum = 0.0
    ssum = 0.0
    rb1 = rb2 = rb3 = 0.0
    species_effects = []

    for species, a, b, c, d in strata:
        n = a + b + c + d
        if n <= 1:
            continue
        row_t = a + b
        row_c = c + d
        col_y = a + c
        col_n = b + d
        expected = row_t * col_y / n
        variance = row_t * row_c * col_y * col_n / (n * n * (n - 1.0))
        sum_ae += a - expected
        sum_var += variance

        ad = a * d
        bc = b * c
        ri = ad / n
        si = bc / n
        rsum += ri
        ssum += si
        rb1 += row_t * ad / (n * n)
        rb2 += (row_t * bc + row_c * ad) / (n * n)
        rb3 += row_c * bc / (n * n)

        # A stratum with no occurrence of the term has zero CMH information.
        # Do not manufacture a species-level odds ratio for such a stratum.
        if col_y == 0 or col_n == 0:
            continue
        aa, bb, cc, dd = map(float, (a, b, c, d))
        corrected = int(min(aa, bb, cc, dd) == 0)
        if corrected:
            aa += 0.5
            bb += 0.5
            cc += 0.5
            dd += 0.5
        log_or = math.log((aa * dd) / (bb * cc))
        variance_log_or = 1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd
        species_effects.append({
            "Species": species, "Target_term_n": a, "Target_nonterm_n": b,
            "Control_term_n": c, "Control_nonterm_n": d,
            "Target_fraction": a / (a + b), "Control_fraction": c / (c + d),
            "Odds_ratio_corrected": math.exp(log_or),
            "Log2_odds_ratio_corrected": log_or / math.log(2.0),
            "LogOR_variance": variance_log_or,
            "Zero_cell_correction": corrected,
        })

    cmh_chi2 = sum_ae * sum_ae / sum_var if sum_var > 0 else math.nan
    cmh_p = chi2_sf(cmh_chi2, 1)
    if rsum > 0 and ssum > 0:
        mh_or = rsum / ssum
        var_log_mh = 0.5 * (
            rb1 / (rsum * rsum) + rb2 / (rsum * ssum) + rb3 / (ssum * ssum)
        )
        se_log_mh = math.sqrt(max(0.0, var_log_mh))
        log_mh = math.log(mh_or)
        ci_low = math.exp(log_mh - Z975 * se_log_mh)
        ci_high = math.exp(log_mh + Z975 * se_log_mh)
    elif rsum == 0 and ssum > 0:
        mh_or, ci_low, ci_high, se_log_mh = 0.0, math.nan, math.nan, math.nan
    elif rsum > 0 and ssum == 0:
        mh_or, ci_low, ci_high, se_log_mh = math.inf, math.nan, math.nan, math.nan
    else:
        mh_or = ci_low = ci_high = se_log_mh = math.nan

    if species_effects:
        weights = [1.0 / x["LogOR_variance"] for x in species_effects]
        mean_log_or = sum(w * math.log(x["Odds_ratio_corrected"])
                          for w, x in zip(weights, species_effects)) / sum(weights)
        q = sum(w * (math.log(x["Odds_ratio_corrected"]) - mean_log_or) ** 2
                for w, x in zip(weights, species_effects))
        df = len(species_effects) - 1
        q_p = chi2_sf(q, df) if df > 0 else math.nan
        i2 = max(0.0, 100.0 * (q - df) / q) if q > 0 and df > 0 else 0.0
    else:
        q = q_p = i2 = math.nan

    return {
        "CMH_Chi_square": cmh_chi2, "CMH_P": cmh_p,
        "MH_Common_OR": mh_or,
        "MH_Log2_OR": math.log(mh_or, 2) if mh_or > 0 and math.isfinite(mh_or) else (
            -math.inf if mh_or == 0 else math.inf if mh_or == math.inf else math.nan
        ),
        "MH_OR_CI95_low": ci_low, "MH_OR_CI95_high": ci_high,
        "MH_LogOR_SE": se_log_mh,
        "Heterogeneity_Q": q, "Heterogeneity_df": max(0, len(species_effects) - 1),
        "Heterogeneity_P": q_p, "I2_percent": i2,
        "species_effects": species_effects,
    }


def analyze_terms(terms, universes, all_species, args):
    results = []
    filtered = []
    effect_cache = {}
    for (peak, database, term), observed in terms.items():
        species_list = all_species[(peak, database)]
        target_universe_total = sum(universes[(peak, s, database)][1] for s in species_list)
        control_universe_total = sum(universes[(peak, s, database)][2] for s in species_list)
        target_hits = sum(x[1] for x in observed.values())
        control_hits = sum(x[3] for x in observed.values())
        species_with_term = sum((x[1] + x[3]) > 0 for x in observed.values())
        total_hits = target_hits + control_hits
        eligible = species_with_term >= args.min_species and total_hits >= args.min_total_hits
        strict_eligible = (
            species_with_term >= args.strict_min_species
            and total_hits >= args.strict_min_total_hits
        )
        if not eligible:
            reasons = []
            if species_with_term < args.min_species:
                reasons.append("SPECIES_LT_MIN")
            if total_hits < args.min_total_hits:
                reasons.append("TOTAL_HITS_LT_MIN")
            filtered.append({
                "Peak_test": peak, "Database": database, "Term": term,
                "Species_total_n": len(species_list),
                "Species_with_term_n": species_with_term,
                "Target_total_hits": target_hits, "Control_total_hits": control_hits,
                "Total_hits": total_hits, "Filter_reason": ";".join(reasons),
            })
            continue

        strata = []
        group = "NA"
        for species in species_list:
            group, tu, cu = universes[(peak, species, database)]
            if species in observed:
                _, a, tu2, c, cu2 = observed[species]
                if tu != tu2 or cu != cu2:
                    raise RuntimeError("Internal universe mismatch")
            else:
                a = c = 0
            strata.append((species, a, tu - a, c, cu - c))
        stat = cmh_statistics(strata)
        enrich_n = sum(x["Target_fraction"] > x["Control_fraction"]
                       for x in stat["species_effects"])
        deplete_n = sum(x["Target_fraction"] < x["Control_fraction"]
                        for x in stat["species_effects"])
        equal_n = len(stat["species_effects"]) - enrich_n - deplete_n
        row = {
            "Peak_test": peak, "Group": group, "Database": database, "Term": term,
            "Species_total_n": len(species_list),
            "Species_with_term_n": species_with_term,
            "Target_universe_total_n": target_universe_total,
            "Target_total_hits": target_hits,
            "Target_pooled_fraction_descriptive": target_hits / target_universe_total,
            "Control_universe_total_n": control_universe_total,
            "Control_total_hits": control_hits,
            "Control_pooled_fraction_descriptive": control_hits / control_universe_total,
            "Total_hits": total_hits, "Strict_filter_pass": "YES" if strict_eligible else "NO",
            "Species_enriched_direction_n": enrich_n,
            "Species_depleted_direction_n": deplete_n,
            "Species_equal_direction_n": equal_n,
            **{k: v for k, v in stat.items() if k != "species_effects"},
        }
        results.append(row)
        effect_cache[(peak, database, term)] = stat["species_effects"]

    grouped = defaultdict(list)
    for row in results:
        grouped[(row["Peak_test"], row["Database"])].append(row)
    for family in grouped.values():
        bh_adjust(family)
    return results, filtered, effect_cache


def leave_one_out_summary(significant, effect_cache):
    rows = []
    for r in significant:
        key = (r["Peak_test"], r["Database"], r["Term"])
        effects = effect_cache[key]
        base_direction = 1 if r["MH_Common_OR"] > 1 else -1 if r["MH_Common_OR"] < 1 else 0
        loo = []
        for omitted in effects:
            strata = []
            for x in effects:
                if x["Species"] == omitted["Species"]:
                    continue
                strata.append((
                    x["Species"], x["Target_term_n"], x["Target_nonterm_n"],
                    x["Control_term_n"], x["Control_nonterm_n"],
                ))
            stat = cmh_statistics(strata)
            loo.append((omitted["Species"], stat["MH_Common_OR"], stat["CMH_P"]))
        finite_or = [x[1] for x in loo if math.isfinite(x[1])]
        finite_p = [x for x in loo if math.isfinite(x[2])]
        worst = max(finite_p, key=lambda x: x[2]) if finite_p else ("NA", math.nan, math.nan)
        direction_stable = all(
            (1 if x[1] > 1 else -1 if x[1] < 1 else 0) == base_direction
            for x in loo if math.isfinite(x[1])
        )
        rows.append({
            "Peak_test": r["Peak_test"], "Database": r["Database"], "Term": r["Term"],
            "Full_MH_Common_OR": r["MH_Common_OR"], "Full_BH_FDR": r["BH_FDR"],
            "LOO_species_n": len(loo),
            "LOO_min_MH_OR": min(finite_or) if finite_or else math.nan,
            "LOO_max_MH_OR": max(finite_or) if finite_or else math.nan,
            "LOO_max_raw_P": worst[2], "LOO_worst_omitted_species": worst[0],
            "LOO_direction_stable": "YES" if direction_stable else "NO",
            "LOO_raw_P_lt_0.05_all": "YES" if finite_p and max(x[2] for x in finite_p) < 0.05 else "NO",
        })
    return rows


def main():
    args = parse_args()
    prefix = args.output_prefix
    print("[1/6] Loading PASS database-specific universes", flush=True)
    universes, all_species, conflicts = load_universes(args.universe_decisions)
    print("[2/6] Loading species-level term counts", flush=True)
    terms, aliases, input_rows, canonical_duplicate_rows, conflicts2 = load_term_counts(
        args.term_counts, universes
    )
    conflicts.extend(conflicts2)
    if conflicts:
        print(f"  Warning: {len(conflicts):,} conflicts detected", flush=True)
    print("[3/6] Running species-stratified CMH tests", flush=True)
    results, filtered, effect_cache = analyze_terms(terms, universes, all_species, args)
    significant = [r for r in results if math.isfinite(r["BH_FDR"]) and r["BH_FDR"] < args.fdr]
    print("[4/6] Running leave-one-species-out checks for FDR-significant terms", flush=True)
    loo = leave_one_out_summary(significant, effect_cache)
    loo_by_key = {(r["Peak_test"], r["Database"], r["Term"]): r for r in loo}
    robust = []
    for r in results:
        direction_n = max(
            r["Species_enriched_direction_n"], r["Species_depleted_direction_n"]
        )
        r["Direction_consistency_fraction"] = direction_n / r["Species_with_term_n"]
        r["Effect_direction"] = (
            "ENRICHED" if r["MH_Common_OR"] > 1 else
            "DEPLETED" if r["MH_Common_OR"] < 1 else "EQUAL"
        )
        reasons = []
        if not (math.isfinite(r["BH_FDR"]) and r["BH_FDR"] < args.fdr):
            reasons.append("FDR_NOT_SIGNIFICANT")
        if r["Strict_filter_pass"] != "YES":
            reasons.append("STRICT_FILTER_FAIL")
        if r["Direction_consistency_fraction"] < args.robust_direction_fraction:
            reasons.append("DIRECTION_CONSISTENCY_LOW")
        effect_ok = (
            r["MH_Common_OR"] >= args.robust_min_enriched_or
            or r["MH_Common_OR"] <= args.robust_max_depleted_or
        )
        if not effect_ok:
            reasons.append("EFFECT_SIZE_SMALL")
        lrow = loo_by_key.get((r["Peak_test"], r["Database"], r["Term"]))
        if lrow is None or lrow["LOO_direction_stable"] != "YES":
            reasons.append("LOO_DIRECTION_UNSTABLE")
        r["Robust_selection_status"] = "PASS" if not reasons else "FAIL"
        r["Robust_selection_reason"] = "NA" if not reasons else ";".join(reasons)
        if not reasons:
            robust.append(r)

    result_fields = [
        "Peak_test", "Group", "Database", "Term", "Species_total_n",
        "Species_with_term_n", "Target_universe_total_n", "Target_total_hits",
        "Target_pooled_fraction_descriptive", "Control_universe_total_n",
        "Control_total_hits", "Control_pooled_fraction_descriptive", "Total_hits",
        "Strict_filter_pass", "Species_enriched_direction_n",
        "Species_depleted_direction_n", "Species_equal_direction_n", "MH_Common_OR",
        "Direction_consistency_fraction", "Effect_direction",
        "MH_Log2_OR", "MH_OR_CI95_low", "MH_OR_CI95_high", "MH_LogOR_SE",
        "CMH_Chi_square", "CMH_P", "BH_FDR", "Heterogeneity_Q",
        "Heterogeneity_df", "Heterogeneity_P", "I2_percent",
        "Robust_selection_status", "Robust_selection_reason",
    ]
    for row in results:
        for field in result_fields:
            if isinstance(row.get(field), float):
                row[field] = fmt(row[field])
    significant.sort(key=lambda r: (r["Peak_test"], r["Database"], float(r["BH_FDR"])))
    results.sort(key=lambda r: (r["Peak_test"], r["Database"], float(r["BH_FDR"])))

    print("[5/6] Writing enrichment tables", flush=True)
    write_tsv(prefix + "_results.tsv", result_fields, results)
    write_tsv(prefix + "_significant_terms.tsv", result_fields, significant)
    write_tsv(prefix + "_filtered_terms.tsv", [
        "Peak_test", "Database", "Term", "Species_total_n", "Species_with_term_n",
        "Target_total_hits", "Control_total_hits", "Total_hits", "Filter_reason",
    ], sorted(filtered, key=lambda r: (r["Peak_test"], r["Database"], r["Term"])))

    effect_fields = [
        "Peak_test", "Database", "Term", "Species", "Target_term_n",
        "Target_nonterm_n", "Control_term_n", "Control_nonterm_n", "Target_fraction",
        "Control_fraction", "Odds_ratio_corrected", "Log2_odds_ratio_corrected",
        "Zero_cell_correction",
    ]
    eh, ew = open_gzip_writer(prefix + "_species_effects.tsv.gz", effect_fields)
    try:
        for r in results:
            key = (r["Peak_test"], r["Database"], r["Term"])
            for x in effect_cache[key]:
                out = {"Peak_test": key[0], "Database": key[1], "Term": key[2], **x}
                for f in ("Target_fraction", "Control_fraction", "Odds_ratio_corrected",
                          "Log2_odds_ratio_corrected"):
                    out[f] = fmt(out[f])
                ew.writerow(out)
    finally:
        eh.close()

    loo_fields = [
        "Peak_test", "Database", "Term", "Full_MH_Common_OR", "Full_BH_FDR",
        "LOO_species_n", "LOO_min_MH_OR", "LOO_max_MH_OR", "LOO_max_raw_P",
        "LOO_worst_omitted_species", "LOO_direction_stable", "LOO_raw_P_lt_0.05_all",
    ]
    for row in loo:
        for f in loo_fields:
            if isinstance(row.get(f), float):
                row[f] = fmt(row[f])
    write_tsv(prefix + "_leave_one_species_out.tsv", loo_fields, loo)

    robust_fields = result_fields + [
        "LOO_species_n", "LOO_min_MH_OR", "LOO_max_MH_OR", "LOO_max_raw_P",
        "LOO_worst_omitted_species", "LOO_direction_stable", "LOO_raw_P_lt_0.05_all",
    ]
    robust_rows = []
    for r in robust:
        key = (r["Peak_test"], r["Database"], r["Term"])
        robust_rows.append({**r, **loo_by_key[key]})
    robust_rows.sort(key=lambda r: (
        r["Peak_test"], r["Database"], float(r["BH_FDR"])
    ))
    write_tsv(prefix + "_robust_terms.tsv", robust_fields, robust_rows)
    write_tsv(
        prefix + "_robust_enriched_terms.tsv", robust_fields,
        [r for r in robust_rows if r["Effect_direction"] == "ENRICHED"],
    )

    robust_enriched = defaultdict(dict)
    for r in robust_rows:
        if r["Effect_direction"] == "ENRICHED":
            robust_enriched[(r["Database"], r["Term"])][r["Peak_test"]] = r
    overlap_rows = []
    # Support both the original exact-length labels and the 50-species
    # peak-window labels.  Only labels present in the current result are used.
    available_peaks = {r["Peak_test"] for r in robust_rows}
    peak_order = [
        peak for peak in (
            "CEST_W34", "CEST_W73", "TREM_W34",
            "CEST_W73_ONLY_VS_W34_ONLY",
            "CEST34", "CEST73", "TREM34",
        ) if peak in available_peaks
    ]
    for (db, term), present in sorted(robust_enriched.items()):
        members = [p for p in peak_order if p in present]
        overlap_rows.append({
            "Database": db, "Term": term,
            "Robust_enriched_peak_tests": ";".join(members),
            "Robust_enriched_peak_test_n": len(members),
            "Overlap_class": "_".join(members) + ("_SHARED" if len(members) > 1 else "_ONLY"),
            **{
                f"{p}_{field}": (
                    present[p][field] if p in present else "NA"
                )
                for p in peak_order
                for field in ("MH_Common_OR", "BH_FDR", "Direction_consistency_fraction")
            },
        })
    overlap_fields = [
        "Database", "Term", "Robust_enriched_peak_tests",
        "Robust_enriched_peak_test_n", "Overlap_class",
    ] + [
        f"{p}_{field}" for p in peak_order
        for field in ("MH_Common_OR", "BH_FDR", "Direction_consistency_fraction")
    ]
    write_tsv(prefix + "_robust_enriched_overlap.tsv", overlap_fields, overlap_rows)

    alias_rows = []
    for (peak, db, canonical), values in sorted(aliases.items()):
        if len(values) > 1:
            alias_rows.append({
                "Peak_test": peak, "Database": db, "Canonical_term": canonical,
                "Original_alias_n": len(values),
                "Original_aliases": ";".join(sorted(values)),
            })
    write_tsv(prefix + "_term_alias_audit.tsv", [
        "Peak_test", "Database", "Canonical_term", "Original_alias_n",
        "Original_aliases",
    ], alias_rows)

    filter_counts = []
    families = sorted(set((k[0], k[1]) for k in terms))
    for peak, db in families:
        all_n = sum(k[0] == peak and k[1] == db for k in terms)
        tested = [r for r in results if r["Peak_test"] == peak and r["Database"] == db]
        sig = [r for r in significant if r["Peak_test"] == peak and r["Database"] == db]
        strict_n = sum(r["Strict_filter_pass"] == "YES" for r in tested)
        filter_counts.append({
            "Peak_test": peak, "Database": db, "All_terms_n": all_n,
            "Main_filter_tested_n": len(tested), "Main_filter_removed_n": all_n - len(tested),
            "Strict_filter_pass_n": strict_n, "BH_FDR_significant_n": len(sig),
            "Significant_enriched_OR_gt_1_n": sum(
                r["MH_Common_OR"] not in {"NA", "-Inf"}
                and float(r["MH_Common_OR"]) > 1 for r in sig
            ),
            "Significant_depleted_OR_lt_1_n": sum(
                r["MH_Common_OR"] not in {"NA", "Inf"}
                and float(r["MH_Common_OR"]) < 1 for r in sig
            ),
        })
    write_tsv(prefix + "_filter_counts.tsv", list(filter_counts[0]) if filter_counts else [], filter_counts)

    conflict_rows = [{
        "Conflict_type": x[0], "Line": x[1], "Peak_test": x[2][0],
        "Species": x[2][1], "Database": x[2][2], "Detail": x[3],
    } for x in conflicts]
    write_tsv(prefix + "_conflicts.tsv", [
        "Conflict_type", "Line", "Peak_test", "Species", "Database", "Detail",
    ], conflict_rows)
    parameters = [
        {"Parameter": "Term_counts", "Value": str(Path(args.term_counts).resolve())},
        {"Parameter": "Universe_decisions", "Value": str(Path(args.universe_decisions).resolve())},
        {"Parameter": "Primary_test", "Value": "species-stratified CMH; no continuity correction"},
        {"Parameter": "Common_OR_CI", "Value": "Mantel-Haenszel OR; Robins-Breslow-Greenland SE"},
        {"Parameter": "FDR_family", "Value": "separate within Peak_test x Database"},
        {"Parameter": "Min_species", "Value": args.min_species},
        {"Parameter": "Min_total_hits", "Value": args.min_total_hits},
        {"Parameter": "Strict_min_species", "Value": args.strict_min_species},
        {"Parameter": "Strict_min_total_hits", "Value": args.strict_min_total_hits},
        {"Parameter": "FDR_threshold", "Value": args.fdr},
        {"Parameter": "KEGG_pathway_canonicalization", "Value": "koNNNNN and mapNNNNN -> mapNNNNN"},
        {"Parameter": "Robust_direction_fraction", "Value": args.robust_direction_fraction},
        {"Parameter": "Robust_min_enriched_OR", "Value": args.robust_min_enriched_or},
        {"Parameter": "Robust_max_depleted_OR", "Value": args.robust_max_depleted_or},
        {"Parameter": "Robust_LOO_rule", "Value": "leave-one-species-out effect direction stable"},
        {"Parameter": "Zero_cells", "Value": "0.5 correction only for per-species OR and heterogeneity"},
    ]
    write_tsv(prefix + "_analysis_parameters.tsv", ["Parameter", "Value"], parameters)

    run_qc = [
        {"Metric": "PASS_universe_units_n", "Value": len(universes)},
        {"Metric": "Peak_test_database_families_n", "Value": len(families)},
        {"Metric": "Input_term_count_rows_n", "Value": input_rows},
        {"Metric": "Canonicalized_KEGG_pathway_duplicate_rows_collapsed_n", "Value": canonical_duplicate_rows},
        {"Metric": "Canonical_term_alias_groups_n", "Value": len(alias_rows)},
        {"Metric": "Unique_term_hypotheses_n", "Value": len(terms)},
        {"Metric": "Main_filter_tested_n", "Value": len(results)},
        {"Metric": "Main_filter_removed_n", "Value": len(filtered)},
        {"Metric": "Strict_filter_pass_n", "Value": sum(r["Strict_filter_pass"] == "YES" for r in results)},
        {"Metric": "BH_FDR_significant_n", "Value": len(significant)},
        {"Metric": "Robust_terms_n", "Value": len(robust)},
        {"Metric": "Robust_enriched_terms_n", "Value": sum(r["Effect_direction"] == "ENRICHED" for r in robust)},
        {"Metric": "Leave_one_species_out_rows_n", "Value": len(loo)},
        {"Metric": "Conflicts_n", "Value": len(conflicts)},
        {"Metric": "Status", "Value": "PASS" if not conflicts and results else "REVIEW_REQUIRED"},
    ]
    write_tsv(prefix + "_run_qc.tsv", ["Metric", "Value"], run_qc)
    print("[6/6] Done", flush=True)
    print(f"  Tested terms: {len(results):,}", flush=True)
    print(f"  FDR-significant terms: {len(significant):,}", flush=True)
    print(f"  Conflicts: {len(conflicts):,}", flush=True)
    print(f"  Status: {'PASS' if not conflicts and results else 'REVIEW_REQUIRED'}", flush=True)


if __name__ == "__main__":
    main()
