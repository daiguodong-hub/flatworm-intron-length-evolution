#!/usr/bin/env bash
set -euo pipefail

# Full posterior event mapping into the 73-bp state on Cestoda branches under
# the selected 50-species BALANCED F3 model. Unlike the 10k benchmark, this
# analyzes all compressed patterns and retains the pattern-level table needed
# for site-resampling confidence intervals.

BASE="${HOME}/Analysis"
ORIGIN="${BASE}/intron_analysis/origin"
ORIGIN50="${BASE}/intron_analysis/origin_50species"
FINE_INPUT_DIR="${FINE_INPUT_DIR:-${ORIGIN50}/step17_fine_ctmc_inputs}"
COARSE_INPUT_DIR="${COARSE_INPUT_DIR:-${ORIGIN50}/step15_ctmc_pattern_inputs}"
MODEL_DIR="${MODEL_DIR:-${ORIGIN50}/step18_fine_ctmc_models/balanced_F2_F3_wide}"
OUTDIR="${OUTDIR:-${ORIGIN50}/step19_fine_ctmc_events/F3_full}"

PYTHON="${PYTHON:-python3}"
EVENT_SCRIPT="${EVENT_SCRIPT:-${ORIGIN}/count_fine_state_ctmc_events.py}"
PATTERNS="${PATTERNS:-${FINE_INPUT_DIR}/All_50_species_fine_ctmc_balanced_patterns.tsv}"
TIP_ORDER="${TIP_ORDER:-${COARSE_INPUT_DIR}/All_50_species_ctmc_balanced_tip_order.tsv}"
BRANCH_REGIMES="${BRANCH_REGIMES:-${COARSE_INPUT_DIR}/All_50_species_ctmc_balanced_branch_regimes.tsv}"
PARAMETERS="${PARAMETERS:-${MODEL_DIR}/All_50_species_fine_ctmc_balanced_F2_F3_wide_parameter_estimates.tsv}"
OUT_PREFIX="${OUT_PREFIX:-${OUTDIR}/All_50_species_fine_ctmc_balanced_F3_events_full}"

EXPECTED_PATTERNS="${EXPECTED_PATTERNS:-438633}"
CHUNK_SIZE="${CHUNK_SIZE:-2000}"
CPU_THREADS="${CPU_THREADS:-8}"

for path in \
    "$EVENT_SCRIPT" "$PATTERNS" "$TIP_ORDER" "$BRANCH_REGIMES" "$PARAMETERS" \
    "${ORIGIN}/benchmark_fine_state_ctmc.py" \
    "${ORIGIN}/fit_branch_regime_ctmc.py" \
    "${ORIGIN}/fit_fine_state_ctmc.py"
do
    [[ -s "$path" ]] || {
        echo "ERROR: missing or empty required file: $path" >&2
        exit 1
    }
done

pattern_n=$(awk 'END {print NR-1}' "$PATTERNS")
tip_n=$(awk -F '\t' 'NR>1 && $2!="" {n++} END {print n+0}' "$TIP_ORDER")
f3_parameter_n=$(awk -F '\t' \
    'NR>1 && $1=="F3" && $3=="FREE" {n++} END {print n+0}' \
    "$PARAMETERS")

[[ "$pattern_n" -eq "$EXPECTED_PATTERNS" ]] || {
    echo "ERROR: expected $EXPECTED_PATTERNS patterns; found $pattern_n" >&2
    exit 1
}
[[ "$tip_n" -eq 50 ]] || {
    echo "ERROR: expected 50 species; found $tip_n" >&2
    exit 1
}
[[ "$f3_parameter_n" -eq 39 ]] || {
    echo "ERROR: expected 39 free F3 parameters; found $f3_parameter_n" >&2
    exit 1
}

mkdir -p "$OUTDIR"
if compgen -G "${OUT_PREFIX}_*.tsv" >/dev/null; then
    echo "ERROR: output files already exist for prefix: $OUT_PREFIX" >&2
    echo "Use a new OUTDIR/OUT_PREFIX rather than deleting prior results." >&2
    exit 1
fi

printf 'Parameter\tValue\n'
printf 'Analysis_status\tFULL\n'
printf 'Model\tF3\n'
printf 'Patterns_total\t%s\n' "$pattern_n"
printf 'Target_regime\tCESTODA\n'
printf 'Destination_state\t73\n'
printf 'Pattern_table\tYES\n'
printf 'Chunk_size\t%s\n' "$CHUNK_SIZE"
printf 'CPU_threads\t%s\n' "$CPU_THREADS"

env \
    PYTHONPATH="${ORIGIN}${PYTHONPATH:+:${PYTHONPATH}}" \
    OMP_NUM_THREADS="$CPU_THREADS" \
    MKL_NUM_THREADS="$CPU_THREADS" \
    OPENBLAS_NUM_THREADS="$CPU_THREADS" \
    NUMEXPR_NUM_THREADS="$CPU_THREADS" \
    "$PYTHON" "$EVENT_SCRIPT" \
        --patterns "$PATTERNS" \
        --tip-order "$TIP_ORDER" \
        --branch-regimes "$BRANCH_REGIMES" \
        --parameter-estimates "$PARAMETERS" \
        --out-prefix "$OUT_PREFIX" \
        --model F3 \
        --target-regime CESTODA \
        --focal-tip-group Cestoda \
        --destination-state 73 \
        --chunk-size "$CHUNK_SIZE" \
        --report-every-chunks 10

echo "PASS: full F3 posterior event mapping completed."
echo "Review: ${OUT_PREFIX}_run_qc.tsv"
echo "Review: ${OUT_PREFIX}_source_summary.tsv"
echo "Review: ${OUT_PREFIX}_branch_source_summary.tsv"
echo "Review: ${OUT_PREFIX}_subregime_source_summary.tsv"
echo "Keep on server for bootstrap: ${OUT_PREFIX}_pattern_source_expectations.tsv"
