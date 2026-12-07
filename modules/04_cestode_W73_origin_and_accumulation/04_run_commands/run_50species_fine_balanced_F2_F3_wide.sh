#!/usr/bin/env bash
set -euo pipefail

# Robustness refit of the two best six-state CTMC models.
# Uses wider parameter bounds and three optimization starts to test whether
# the F2/F3 likelihoods and biologically important rates are stable.

BASE="${HOME}/Analysis"
ORIGIN="${BASE}/intron_analysis/origin"
ORIGIN50="${BASE}/intron_analysis/origin_50species"
FINE_INPUT_DIR="${FINE_INPUT_DIR:-${ORIGIN50}/step17_fine_ctmc_inputs}"
COARSE_INPUT_DIR="${COARSE_INPUT_DIR:-${ORIGIN50}/step15_ctmc_pattern_inputs}"
INITIAL_DIR="${INITIAL_DIR:-${ORIGIN50}/step18_fine_ctmc_models/balanced_F0_F1_F2_F3_full}"
OUTDIR="${OUTDIR:-${ORIGIN50}/step18_fine_ctmc_models/balanced_F2_F3_wide}"
PYTHON="${PYTHON:-python3}"
FIT_SCRIPT="${FIT_SCRIPT:-${ORIGIN}/fit_fine_state_ctmc.py}"

PATTERNS="${PATTERNS:-${FINE_INPUT_DIR}/All_50_species_fine_ctmc_balanced_patterns.tsv}"
TIP_ORDER="${TIP_ORDER:-${COARSE_INPUT_DIR}/All_50_species_ctmc_balanced_tip_order.tsv}"
BRANCH_REGIMES="${BRANCH_REGIMES:-${COARSE_INPUT_DIR}/All_50_species_ctmc_balanced_branch_regimes.tsv}"
INITIAL_PARAMETERS="${INITIAL_PARAMETERS:-${INITIAL_DIR}/All_50_species_fine_ctmc_balanced_F0_F1_F2_F3_full_parameter_estimates.tsv}"
OUT_PREFIX="${OUT_PREFIX:-${OUTDIR}/All_50_species_fine_ctmc_balanced_F2_F3_wide}"

EXPECTED_PATTERNS="${EXPECTED_PATTERNS:-438633}"
CPU_THREADS="${CPU_THREADS:-8}"
CHUNK_SIZE="${CHUNK_SIZE:-20000}"
MAXITER="${MAXITER:-500}"
N_STARTS="${N_STARTS:-3}"
DEVICE="${DEVICE:-cpu}"

for path in \
    "$FIT_SCRIPT" "$PATTERNS" "$TIP_ORDER" "$BRANCH_REGIMES" \
    "$INITIAL_PARAMETERS"
do
    [[ -s "$path" ]] || {
        echo "ERROR: missing or empty required file: $path" >&2
        exit 1
    }
done

tip_n=$(awk -F '\t' 'NR>1 && $2!="" {n++} END {print n+0}' "$TIP_ORDER")
pattern_n=$(awk 'END {print NR-1}' "$PATTERNS")
f2_parameter_n=$(awk -F '\t' \
    'NR>1 && $1=="F2" && $3=="FREE" {n++} END {print n+0}' \
    "$INITIAL_PARAMETERS")
f3_parameter_n=$(awk -F '\t' \
    'NR>1 && $1=="F3" && $3=="FREE" {n++} END {print n+0}' \
    "$INITIAL_PARAMETERS")

[[ "$tip_n" -eq 50 ]] || {
    echo "ERROR: expected 50 species; found $tip_n" >&2
    exit 1
}
[[ "$pattern_n" -eq "$EXPECTED_PATTERNS" ]] || {
    echo "ERROR: expected $EXPECTED_PATTERNS patterns; found $pattern_n" >&2
    exit 1
}
[[ "$f2_parameter_n" -eq 35 ]] || {
    echo "ERROR: expected 35 free F2 estimates; found $f2_parameter_n" >&2
    exit 1
}
[[ "$f3_parameter_n" -eq 39 ]] || {
    echo "ERROR: expected 39 free F3 estimates; found $f3_parameter_n" >&2
    exit 1
}

mkdir -p "$OUTDIR"
if compgen -G "${OUT_PREFIX}_*.tsv" >/dev/null; then
    echo "ERROR: output files already exist for prefix: $OUT_PREFIX" >&2
    exit 1
fi

"$PYTHON" - <<'PY'
import numpy
import scipy
import torch
print("NumPy", numpy.__version__)
print("SciPy", scipy.__version__)
print("PyTorch", torch.__version__)
print("CUDA", torch.cuda.is_available())
PY

printf 'Parameter\tValue\n'
printf 'Patterns\t%s\n' "$PATTERNS"
printf 'Initial_parameters\t%s\n' "$INITIAL_PARAMETERS"
printf 'Models\tF2,F3\n'
printf 'Base_log_bounds\t-20,8\n'
printf 'Effect_log_bounds\t-12,12\n'
printf 'Maxiter_per_start\t%s\n' "$MAXITER"
printf 'Starts_per_model\t%s\n' "$N_STARTS"
printf 'Chunk_size\t%s\n' "$CHUNK_SIZE"
printf 'CPU_threads\t%s\n' "$CPU_THREADS"

env \
    OMP_NUM_THREADS="$CPU_THREADS" \
    MKL_NUM_THREADS="$CPU_THREADS" \
    OPENBLAS_NUM_THREADS="$CPU_THREADS" \
    NUMEXPR_NUM_THREADS="$CPU_THREADS" \
    "$PYTHON" "$FIT_SCRIPT" \
        --patterns "$PATTERNS" \
        --tip-order "$TIP_ORDER" \
        --branch-regimes "$BRANCH_REGIMES" \
        --out-prefix "$OUT_PREFIX" \
        --models F2,F3 \
        --device "$DEVICE" \
        --chunk-size "$CHUNK_SIZE" \
        --maxiter "$MAXITER" \
        --n-starts "$N_STARTS" \
        --initial-parameters "$INITIAL_PARAMETERS" \
        --random-seed 20260911 \
        --start-jitter 0.25 \
        --base-log-lower -20 \
        --base-log-upper 8 \
        --effect-log-lower -12 \
        --effect-log-upper 12 \
        --ftol 1e-10 \
        --gtol 1e-6 \
        --maxls 50 \
        --report-every 1

echo "PASS: 50-species BALANCED F2/F3 wide-bound multistart refit completed."
echo "Review: ${OUT_PREFIX}_run_qc.tsv"
echo "Review: ${OUT_PREFIX}_model_comparisons.tsv"
echo "Review: ${OUT_PREFIX}_model_fits.tsv"
echo "Review: ${OUT_PREFIX}_optimization_runs.tsv"
echo "Review: ${OUT_PREFIX}_parameter_estimates.tsv"
echo "Review: ${OUT_PREFIX}_rate_matrices.tsv"
