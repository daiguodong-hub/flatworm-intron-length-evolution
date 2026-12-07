#!/usr/bin/env bash
set -euo pipefail

# Nonparametric uncertainty for the 50-species BALANCED F3 event mapping.
# Primary inference: Orthogroup-cluster bootstrap.
# Sensitivity analysis: site-level multinomial bootstrap.

BASE="${HOME}/Analysis"
ORIGIN="${BASE}/intron_analysis/origin"
ORIGIN50="${BASE}/intron_analysis/origin_50species"
FINE_INPUT_DIR="${FINE_INPUT_DIR:-${ORIGIN50}/step17_fine_ctmc_inputs}"
EVENT_FULL_DIR="${EVENT_FULL_DIR:-${ORIGIN50}/step19_fine_ctmc_events/F3_full}"
OUTDIR="${OUTDIR:-${ORIGIN50}/step19_fine_ctmc_events/F3_bootstrap}"

PYTHON="${PYTHON:-python3}"
BOOTSTRAP_SCRIPT="${BOOTSTRAP_SCRIPT:-${ORIGIN}/bootstrap_fine_event_contributions.py}"
PATTERN_EXPECTATIONS="${PATTERN_EXPECTATIONS:-${EVENT_FULL_DIR}/All_50_species_fine_ctmc_balanced_F3_events_full_pattern_source_expectations.tsv}"
SITE_TO_PATTERN="${SITE_TO_PATTERN:-${FINE_INPUT_DIR}/All_50_species_fine_ctmc_balanced_site_to_pattern.tsv}"
SOURCE_SUMMARY="${SOURCE_SUMMARY:-${EVENT_FULL_DIR}/All_50_species_fine_ctmc_balanced_F3_events_full_source_summary.tsv}"
OUT_PREFIX="${OUT_PREFIX:-${OUTDIR}/All_50_species_fine_ctmc_balanced_F3_events_bootstrap}"

EXPECTED_PATTERNS="${EXPECTED_PATTERNS:-438633}"
EXPECTED_SITES="${EXPECTED_SITES:-649966}"
EXPECTED_FOCAL_SITES="${EXPECTED_FOCAL_SITES:-27802}"
REPLICATES="${REPLICATES:-2000}"
BATCH_SIZE="${BATCH_SIZE:-50}"
RANDOM_SEED="${RANDOM_SEED:-20260827}"
CPU_THREADS="${CPU_THREADS:-8}"

for path in \
    "$BOOTSTRAP_SCRIPT" "$PATTERN_EXPECTATIONS" \
    "$SITE_TO_PATTERN" "$SOURCE_SUMMARY"
do
    [[ -s "$path" ]] || {
        echo "ERROR: missing or empty required file: $path" >&2
        exit 1
    }
done

pattern_n=$(awk 'END {print NR-1}' "$PATTERN_EXPECTATIONS")
site_n=$(awk 'END {print NR-1}' "$SITE_TO_PATTERN")
focal_site_n=$(awk -F '\t' \
    'NR>1 && $1=="FOCAL_EXACT_73_SITES" {print $2; exit}' \
    "$SOURCE_SUMMARY")

[[ "$pattern_n" -eq "$EXPECTED_PATTERNS" ]] || {
    echo "ERROR: expected $EXPECTED_PATTERNS pattern rows; found $pattern_n" >&2
    exit 1
}
[[ "$site_n" -eq "$EXPECTED_SITES" ]] || {
    echo "ERROR: expected $EXPECTED_SITES site-map rows; found $site_n" >&2
    exit 1
}
[[ "$focal_site_n" -eq "$EXPECTED_FOCAL_SITES" ]] || {
    echo "ERROR: expected $EXPECTED_FOCAL_SITES focal sites; found ${focal_site_n:-NONE}" >&2
    exit 1
}

env \
    PYTHONPATH="${ORIGIN}${PYTHONPATH:+:${PYTHONPATH}}" \
    OMP_NUM_THREADS="$CPU_THREADS" \
    MKL_NUM_THREADS="$CPU_THREADS" \
    OPENBLAS_NUM_THREADS="$CPU_THREADS" \
    NUMEXPR_NUM_THREADS="$CPU_THREADS" \
    "$PYTHON" -c 'import numpy; print("NumPy", numpy.__version__)'

mkdir -p "$OUTDIR"
if compgen -G "${OUT_PREFIX}_*.tsv" >/dev/null; then
    echo "ERROR: output files already exist for prefix: $OUT_PREFIX" >&2
    echo "Use a new OUTDIR/OUT_PREFIX rather than deleting prior results." >&2
    exit 1
fi

printf 'Parameter\tValue\n'
printf 'Analysis\tF3 event-contribution bootstrap\n'
printf 'Primary_scheme\tORTHOGROUP_CLUSTER\n'
printf 'Sensitivity_scheme\tSITE_MULTINOMIAL\n'
printf 'Patterns\t%s\n' "$pattern_n"
printf 'Sites\t%s\n' "$site_n"
printf 'Focal_exact_73_sites\t%s\n' "$focal_site_n"
printf 'Replicates_per_scheme\t%s\n' "$REPLICATES"
printf 'Confidence_level\t0.95\n'
printf 'Random_seed\t%s\n' "$RANDOM_SEED"

env \
    PYTHONPATH="${ORIGIN}${PYTHONPATH:+:${PYTHONPATH}}" \
    OMP_NUM_THREADS="$CPU_THREADS" \
    MKL_NUM_THREADS="$CPU_THREADS" \
    OPENBLAS_NUM_THREADS="$CPU_THREADS" \
    NUMEXPR_NUM_THREADS="$CPU_THREADS" \
    "$PYTHON" "$BOOTSTRAP_SCRIPT" \
        --pattern-expectations "$PATTERN_EXPECTATIONS" \
        --site-to-pattern "$SITE_TO_PATTERN" \
        --source-summary "$SOURCE_SUMMARY" \
        --out-prefix "$OUT_PREFIX" \
        --replicates "$REPLICATES" \
        --batch-size "$BATCH_SIZE" \
        --random-seed "$RANDOM_SEED" \
        --confidence-level 0.95 \
        --report-every 250

echo "PASS: 50-species F3 event-contribution bootstrap completed."
echo "Primary inference: ORTHOGROUP_CLUSTER confidence intervals."
echo "Sensitivity analysis: SITE_MULTINOMIAL confidence intervals."
echo "Review: ${OUT_PREFIX}_run_qc.tsv"
echo "Review: ${OUT_PREFIX}_ci_summary.tsv"
echo "Review: ${OUT_PREFIX}_contrast_summary.tsv"
echo "Review: ${OUT_PREFIX}_analysis_parameters.tsv"
