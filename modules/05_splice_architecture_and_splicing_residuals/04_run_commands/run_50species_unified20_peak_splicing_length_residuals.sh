#!/usr/bin/env bash
set -euo pipefail

# Continuous-length correction of peak-intron splicing efficiency.
# Runs a strict MAIN analysis and an inclusive sensitivity analysis.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${PYTHON:-python3}"
EVIDENCE="${EVIDENCE:-${HOME}/Analysis/data/RNA-seq/rnaseq_unified20_intron_splicing_evidence_v2/All_50_species_RNAseq_unified20_peak_intron_splicing_evidence.tsv}"
OUTROOT="${OUTROOT:-${HOME}/Analysis/data/RNA-seq/rnaseq_unified20_peak_splicing_length_residuals_v1}"
ANALYSIS_SCRIPT="${ANALYSIS_SCRIPT:-${SCRIPT_DIR}/test_peak_splicing_length_residuals.py}"
EXPECTED_ROWS="${EXPECTED_ROWS:-1221241}"
BOOTSTRAP="${BOOTSTRAP:-10000}"

for path in "$EVIDENCE" "$ANALYSIS_SCRIPT"; do
    [[ -s "$path" ]] || {
        echo "ERROR: missing or empty required file: $path" >&2
        exit 1
    }
done

actual_rows=$(awk 'END {print NR-1}' "$EVIDENCE")
[[ "$actual_rows" -eq "$EXPECTED_ROWS" ]] || {
    echo "ERROR: expected $EXPECTED_ROWS evidence rows; found $actual_rows" >&2
    exit 1
}

run_one() {
    local label="$1"
    local tiers="$2"
    local prefix="$3"
    local outdir="${OUTROOT}/${label}"
    mkdir -p "$outdir"
    "$PYTHON" "$ANALYSIS_SCRIPT" \
        --evidence "$EVIDENCE" \
        --outdir "$outdir" \
        --prefix "$prefix" \
        --include-tiers "$tiers" \
        --thresholds 5,10,20 \
        --continuous-windows 5,9,13 \
        --local-flank-widths 5,10,15 \
        --primary-continuous-window 9 \
        --primary-local-width 10 \
        --baseline-min-length 20 \
        --baseline-max-length 200 \
        --min-baseline-per-length 10 \
        --min-target-introns 20 \
        --min-flank-introns 20 \
        --bootstrap "$BOOTSTRAP" \
        --seed 20260911 \
        --expected-input-rows "$EXPECTED_ROWS"
}

echo "[1/2] MAIN libraries"
run_one \
    main \
    MAIN \
    All_50_species_RNAseq_unified20_peak_splicing_length_residual_main

echo "[2/2] MAIN plus SENSITIVITY_ONLY libraries"
run_one \
    inclusive_sensitivity \
    MAIN,SENSITIVITY_ONLY \
    All_50_species_RNAseq_unified20_peak_splicing_length_residual_inclusive

echo "PASS: both length-corrected splicing analyses completed."
echo "Results: $OUTROOT"
