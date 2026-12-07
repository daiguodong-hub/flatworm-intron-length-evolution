#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
PROGRAM="${PROGRAM:-${BASE}/intron_analysis/peak_mechanism/test_species_stratified_function_enrichment.py}"
STEP6="${STEP6:-${BASE}/intron_analysis/peak_mechanism_50species/peak_window_biological_significance/step6_comparable_function_matrices_v1}"
INPUT_PREFIX="${INPUT_PREFIX:-${STEP6}/All_50_species_peak_window_comparable_function}"
TERM_COUNTS="${TERM_COUNTS:-${INPUT_PREFIX}_term_counts_by_species.tsv}"
UNIVERSE_DECISIONS="${UNIVERSE_DECISIONS:-${INPUT_PREFIX}_universe_decisions.tsv}"
UPSTREAM_QC="${UPSTREAM_QC:-${INPUT_PREFIX}_run_qc.tsv}"
UPSTREAM_CONFLICTS="${UPSTREAM_CONFLICTS:-${INPUT_PREFIX}_conflicts.tsv}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/peak_mechanism_50species/peak_window_biological_significance/step7_species_stratified_function_enrichment_v1}"
PREFIX="${OUTDIR}/All_50_species_peak_window_function_enrichment"

MIN_SPECIES="${MIN_SPECIES:-3}"
MIN_TOTAL_HITS="${MIN_TOTAL_HITS:-10}"
STRICT_MIN_SPECIES="${STRICT_MIN_SPECIES:-5}"
STRICT_MIN_TOTAL_HITS="${STRICT_MIN_TOTAL_HITS:-20}"
FDR="${FDR:-0.05}"
ROBUST_DIRECTION_FRACTION="${ROBUST_DIRECTION_FRACTION:-0.70}"
ROBUST_MIN_ENRICHED_OR="${ROBUST_MIN_ENRICHED_OR:-1.25}"
ROBUST_MAX_DEPLETED_OR="${ROBUST_MAX_DEPLETED_OR:-0.80}"

for required in "$PROGRAM" "$TERM_COUNTS" "$UNIVERSE_DECISIONS" \
                "$UPSTREAM_QC" "$UPSTREAM_CONFLICTS"; do
    [[ -s "$required" ]] || { echo "ERROR: missing or empty required file: $required" >&2; exit 1; }
done
upstream_status=$(awk -F '\t' '$1=="Status" {print $2}' "$UPSTREAM_QC")
upstream_conflicts=$(awk 'NR>1 && NF>0 {n++} END{print n+0}' "$UPSTREAM_CONFLICTS")
upstream_pass_units=$(awk -F '\t' '$1=="Universe_QC_PASS_n" {print $2}' "$UPSTREAM_QC")
if [[ "$upstream_status" != PASS ]]; then
    echo "ERROR: comparable-universe QC is not PASS: ${upstream_status:-MISSING}" >&2
    exit 1
fi
if [[ "$upstream_conflicts" -ne 0 ]]; then
    echo "ERROR: upstream conflict rows detected: $upstream_conflicts" >&2
    exit 1
fi
if [[ "${upstream_pass_units:-0}" -le 0 ]]; then
    echo "ERROR: upstream contains no PASS universe units." >&2
    exit 1
fi
if [[ -e "${PREFIX}_run_qc.tsv" ]]; then
    echo "ERROR: output already exists: ${PREFIX}_run_qc.tsv" >&2
    echo "Use a fresh OUTDIR for an independent rerun." >&2
    exit 1
fi
mkdir -p "$OUTDIR"

echo "Term counts:             $TERM_COUNTS"
echo "Universe decisions:      $UNIVERSE_DECISIONS"
echo "PASS universe units:     $upstream_pass_units"
echo "Minimum species/hits:    $MIN_SPECIES / $MIN_TOTAL_HITS"
echo "Strict species/hits:     $STRICT_MIN_SPECIES / $STRICT_MIN_TOTAL_HITS"
echo "FDR threshold:           $FDR"
echo "Direction consistency:   $ROBUST_DIRECTION_FRACTION"
echo "Robust enriched OR:      >= $ROBUST_MIN_ENRICHED_OR"
echo "Robust depleted OR:      <= $ROBUST_MAX_DEPLETED_OR"
echo "Output directory:        $OUTDIR"

python3 "$PROGRAM" \
    --term-counts "$TERM_COUNTS" \
    --universe-decisions "$UNIVERSE_DECISIONS" \
    --output-prefix "$PREFIX" \
    --min-species "$MIN_SPECIES" \
    --min-total-hits "$MIN_TOTAL_HITS" \
    --strict-min-species "$STRICT_MIN_SPECIES" \
    --strict-min-total-hits "$STRICT_MIN_TOTAL_HITS" \
    --fdr "$FDR" \
    --robust-direction-fraction "$ROBUST_DIRECTION_FRACTION" \
    --robust-min-enriched-or "$ROBUST_MIN_ENRICHED_OR" \
    --robust-max-depleted-or "$ROBUST_MAX_DEPLETED_OR"

status=$(awk -F '\t' '$1=="Status" {print $2}' "${PREFIX}_run_qc.tsv")
conflicts=$(awk -F '\t' '$1=="Conflicts_n" {print $2}' "${PREFIX}_run_qc.tsv")
tested=$(awk -F '\t' '$1=="Main_filter_tested_n" {print $2}' "${PREFIX}_run_qc.tsv")
significant=$(awk -F '\t' '$1=="BH_FDR_significant_n" {print $2}' "${PREFIX}_run_qc.tsv")
robust=$(awk -F '\t' '$1=="Robust_terms_n" {print $2}' "${PREFIX}_run_qc.tsv")
echo "Run status:              $status"
echo "Tested terms:            ${tested:-0}"
echo "FDR-significant terms:   ${significant:-0}"
echo "Robust terms:            ${robust:-0}"
echo "Conflicts:               ${conflicts:-0}"
if [[ "$status" != PASS || "${conflicts:-0}" -ne 0 ]]; then
    echo "ERROR: enrichment analysis requires review." >&2
    exit 1
fi
echo "Completed. Review:"
echo "  ${PREFIX}_run_qc.tsv"
echo "  ${PREFIX}_filter_counts.tsv"
echo "  ${PREFIX}_robust_terms.tsv"
echo "  ${PREFIX}_robust_enriched_terms.tsv"
echo "  ${PREFIX}_robust_enriched_overlap.tsv"
echo "  ${PREFIX}_leave_one_species_out.tsv"
echo "  ${PREFIX}_conflicts.tsv"
