#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
PROGRAM="${PROGRAM:-${BASE}/intron_analysis/peak_mechanism/build_comparable_function_matrices.py}"
STEP5="${STEP5:-${BASE}/intron_analysis/peak_mechanism_50species/peak_window_biological_significance/step5_unified_eggnog_annotations_v1}"
INPUT_PREFIX="${INPUT_PREFIX:-${STEP5}/All_50_species_peak_window_unified_eggnog}"
GENE_SETS="${GENE_SETS:-${INPUT_PREFIX}_gene_sets_foreground_background.tsv}"
ANNOTATION_MANIFEST="${ANNOTATION_MANIFEST:-${INPUT_PREFIX}_species_manifest.tsv}"
UPSTREAM_QC="${UPSTREAM_QC:-${INPUT_PREFIX}_run_qc.tsv}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/peak_mechanism_50species/peak_window_biological_significance/step6_comparable_function_matrices_v1}"
PREFIX="${OUTDIR}/All_50_species_peak_window_comparable_function"
DATABASES="${DATABASES:-GO,KEGG_KO,KEGG_PATHWAY,COG,PFAM}"
MIN_ROLE_UNIVERSE="${MIN_ROLE_UNIVERSE:-20}"

for required in "$PROGRAM" "$GENE_SETS" "$ANNOTATION_MANIFEST" "$UPSTREAM_QC"; do
    [[ -s "$required" ]] || { echo "ERROR: missing or empty required file: $required" >&2; exit 1; }
done
upstream_status=$(awk -F '\t' '$1=="Run_status" {print $2}' "$UPSTREAM_QC")
if [[ "$upstream_status" != PASS ]]; then
    echo "ERROR: upstream unified eggNOG QC is not PASS: ${upstream_status:-MISSING}" >&2
    echo "Inspect: $UPSTREAM_QC" >&2
    exit 1
fi
if [[ -e "${PREFIX}_run_qc.tsv" ]]; then
    echo "ERROR: output already exists: ${PREFIX}_run_qc.tsv" >&2
    echo "Use a fresh OUTDIR for an independent rerun." >&2
    exit 1
fi
mkdir -p "$OUTDIR"

echo "Gene sets:            $GENE_SETS"
echo "Annotation manifest:  $ANNOTATION_MANIFEST"
echo "Databases:            $DATABASES"
echo "Minimum role universe: $MIN_ROLE_UNIVERSE"
echo "Output directory:     $OUTDIR"

python3 "$PROGRAM" \
    --gene-sets "$GENE_SETS" \
    --annotation-manifest "$ANNOTATION_MANIFEST" \
    --databases "$DATABASES" \
    --min-role-universe "$MIN_ROLE_UNIVERSE" \
    --output-prefix "$PREFIX"

status=$(awk -F '\t' '$1=="Status" {print $2}' "${PREFIX}_run_qc.tsv")
pass_n=$(awk -F '\t' '$1=="Universe_QC_PASS_n" {print $2}' "${PREFIX}_run_qc.tsv")
review_n=$(awk -F '\t' '$1=="Universe_QC_REVIEW_REQUIRED_n" {print $2}' "${PREFIX}_run_qc.tsv")
echo "Comparable-universe status: $status"
echo "PASS units:                  ${pass_n:-0}"
echo "REVIEW_REQUIRED units:       ${review_n:-0}"
if [[ "${pass_n:-0}" -eq 0 ]]; then
    echo "ERROR: no species/database comparison unit passed the minimum universe threshold." >&2
    exit 1
fi
echo "Completed. REVIEW_REQUIRED is allowed when some small species/database units are excluded."
echo "Review:"
echo "  ${PREFIX}_run_qc.tsv"
echo "  ${PREFIX}_universe_decisions.tsv"
echo "  ${PREFIX}_universe_by_species_database.tsv"
echo "  ${PREFIX}_file_audit.tsv"
echo "  ${PREFIX}_conflicts.tsv"
