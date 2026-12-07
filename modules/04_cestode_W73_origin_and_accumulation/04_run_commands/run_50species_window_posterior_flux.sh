#!/usr/bin/env bash
set -euo pipefail

# Three additional destination/lineage combinations under the same fitted F3
# model. Cestoda->73 has already been mapped by the existing F3_full workflow.
BASE="${HOME}/Analysis/intron_analysis"
ORIGIN="${BASE}/origin"
ORIGIN50="${BASE}/origin_50species"
MODE="${MODE:-benchmark}"
[[ "$MODE" == benchmark || "$MODE" == full ]] || {
  echo "ERROR: MODE must be benchmark or full" >&2; exit 1;
}

EVENT_SCRIPT="${EVENT_SCRIPT:-${ORIGIN}/count_fine_state_ctmc_events.py}"
PATTERNS="${PATTERNS:-${ORIGIN50}/step17_fine_ctmc_inputs/All_50_species_fine_ctmc_balanced_patterns.tsv}"
TIP_ORDER="${TIP_ORDER:-${ORIGIN50}/step15_ctmc_pattern_inputs/All_50_species_ctmc_balanced_tip_order.tsv}"
BRANCH_REGIMES="${BRANCH_REGIMES:-${ORIGIN50}/step15_ctmc_pattern_inputs/All_50_species_ctmc_balanced_branch_regimes.tsv}"
PARAMETERS="${PARAMETERS:-${ORIGIN50}/step18_fine_ctmc_models/balanced_F2_F3_wide/All_50_species_fine_ctmc_balanced_F2_F3_wide_parameter_estimates.tsv}"
OUTDIR="${OUTDIR:-${ORIGIN50}/step19_fine_ctmc_events/window_flux_${MODE}}"
PYTHON="${PYTHON:-python3}"
CPU_THREADS="${CPU_THREADS:-4}"
CHUNK_SIZE="${CHUNK_SIZE:-1000}"
BENCHMARK_PATTERNS="${BENCHMARK_PATTERNS:-50000}"

for path in "$EVENT_SCRIPT" "$PATTERNS" "$TIP_ORDER" "$BRANCH_REGIMES" "$PARAMETERS" \
  "${ORIGIN}/benchmark_fine_state_ctmc.py" \
  "${ORIGIN}/fit_branch_regime_ctmc.py" \
  "${ORIGIN}/fit_fine_state_ctmc.py"; do
  [[ -s "$path" ]] || { echo "ERROR: missing or empty required file: $path" >&2; exit 1; }
done
"$PYTHON" -c 'import numpy, scipy, torch' || {
  echo "ERROR: numpy, scipy, and torch are required in this Python environment" >&2; exit 1;
}
pattern_n=$(awk 'END {print NR-1}' "$PATTERNS")
[[ "$pattern_n" -eq 438633 ]] || {
  echo "ERROR: expected 438633 compressed patterns; found $pattern_n" >&2; exit 1;
}
mkdir -p "$OUTDIR"

run_case() {
  local regime="$1" state="$2" label="$3"
  local prefix="${OUTDIR}/All_50_species_F3_window_flux_${MODE}_${label}"
  local qc="${prefix}_run_qc.tsv"
  local expected_status="PASS"
  [[ "$MODE" == benchmark ]] && expected_status="TESTING_ONLY"
  if [[ -s "$qc" ]] && awk -F '\t' -v s="$expected_status" \
    '$1=="Run_status" && $2==s {ok=1} END {exit !ok}' "$qc"; then
    echo "SKIP: $label already completed and passed QC"
    return
  fi
  if compgen -G "${prefix}_*.tsv" >/dev/null; then
    echo "ERROR: partial or failed outputs already exist for $label" >&2
    echo "Choose a fresh OUTDIR; existing data will not be overwritten." >&2
    exit 1
  fi
  local opts=(--patterns "$PATTERNS" --tip-order "$TIP_ORDER"
    --branch-regimes "$BRANCH_REGIMES" --parameter-estimates "$PARAMETERS"
    --out-prefix "$prefix" --model F3 --target-regime "$regime"
    --focal-tip-group "$regime" --destination-state "$state"
    --chunk-size "$CHUNK_SIZE" --report-every-chunks 10)
  if [[ "$MODE" == benchmark ]]; then
    opts+=(--max-patterns "$BENCHMARK_PATTERNS" --no-pattern-table)
  fi
  echo "START: $label ($MODE; $regime branches; destination $state)"
  env PYTHONPATH="${ORIGIN}${PYTHONPATH:+:${PYTHONPATH}}" \
    OMP_NUM_THREADS="$CPU_THREADS" MKL_NUM_THREADS="$CPU_THREADS" \
    OPENBLAS_NUM_THREADS="$CPU_THREADS" NUMEXPR_NUM_THREADS="$CPU_THREADS" \
    "$PYTHON" "$EVENT_SCRIPT" "${opts[@]}"
  [[ -s "$qc" ]] && awk -F '\t' -v s="$expected_status" \
    '$1=="Run_status" && $2==s {ok=1} END {exit !ok}' "$qc" || {
      echo "ERROR: $label did not produce expected QC status" >&2; exit 1;
    }
  echo "DONE: $label"
}

run_case CESTODA 34 Cestoda34
run_case TREMATODA 34 Trematoda34
run_case TREMATODA 73 Trematoda73

echo "PASS: three ${MODE} posterior-flux cases completed in $OUTDIR"
echo "The prior Cestoda73 F3_full run is the fourth full comparison cell."
echo "Inspect each *_run_qc.tsv and *_source_summary.tsv before interpreting events."
