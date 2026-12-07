#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
PREP_PROGRAM="${PREP_PROGRAM:-${BASE}/intron_analysis/peak_mechanism/prepare_50species_peak_window_function_interpretation_inputs.py}"
REDUCE_PROGRAM="${REDUCE_PROGRAM:-${BASE}/intron_analysis/peak_mechanism/annotate_reduce_peak_function_terms.py}"
STEP7="${STEP7:-${BASE}/intron_analysis/peak_mechanism_50species/peak_window_biological_significance/step7_species_stratified_function_enrichment_v1}"
INPUT_PREFIX="${INPUT_PREFIX:-${STEP7}/All_50_species_peak_window_function_enrichment}"
ROBUST_TERMS="${ROBUST_TERMS:-${INPUT_PREFIX}_robust_terms.tsv}"
ROBUST_ENRICHED="${ROBUST_ENRICHED:-${INPUT_PREFIX}_robust_enriched_terms.tsv}"
UPSTREAM_QC="${UPSTREAM_QC:-${INPUT_PREFIX}_run_qc.tsv}"

RESOURCE_DIR="${RESOURCE_DIR:-${HOME}/database/function_ontology}"
GO_OBO="${GO_OBO:-${RESOURCE_DIR}/go-basic.obo}"
KEGG_KO_LIST="${KEGG_KO_LIST:-${RESOURCE_DIR}/kegg_ko.list}"
KEGG_PATHWAY_LIST="${KEGG_PATHWAY_LIST:-${RESOURCE_DIR}/kegg_pathway.list}"

OUTDIR="${OUTDIR:-${BASE}/intron_analysis/peak_mechanism_50species/peak_window_biological_significance/step8_function_term_reduction_v1}"
PREP_PREFIX="${OUTDIR}/All_50_species_peak_window_function_interpretation_input"
REDUCE_PREFIX="${OUTDIR}/All_50_species_peak_window_function_interpretation"

for required in "$PREP_PROGRAM" "$REDUCE_PROGRAM" "$ROBUST_TERMS" \
                "$ROBUST_ENRICHED" "$UPSTREAM_QC" "$GO_OBO" \
                "$KEGG_KO_LIST" "$KEGG_PATHWAY_LIST"; do
    [[ -s "$required" ]] || { echo "ERROR: missing or empty required file: $required" >&2; exit 1; }
done
status=$(awk -F '\t' '$1=="Status" {print $2}' "$UPSTREAM_QC")
conflicts=$(awk -F '\t' '$1=="Conflicts_n" {print $2}' "$UPSTREAM_QC")
if [[ "$status" != PASS || "${conflicts:-0}" -ne 0 ]]; then
    echo "ERROR: upstream enrichment QC is not clean PASS." >&2
    exit 1
fi
if [[ -e "${REDUCE_PREFIX}_run_qc.tsv" ]]; then
    echo "ERROR: output already exists: ${REDUCE_PREFIX}_run_qc.tsv" >&2
    echo "Use a fresh OUTDIR for an independent rerun." >&2
    exit 1
fi
mkdir -p "$OUTDIR"

echo "Robust terms:       $ROBUST_TERMS"
echo "GO ontology:        $GO_OBO"
echo "KEGG KO names:      $KEGG_KO_LIST"
echo "KEGG pathway names: $KEGG_PATHWAY_LIST"
echo "Output directory:   $OUTDIR"

python3 "$PREP_PROGRAM" \
    --robust-terms "$ROBUST_TERMS" \
    --robust-enriched "$ROBUST_ENRICHED" \
    --output-prefix "$PREP_PREFIX"

python3 "$REDUCE_PROGRAM" \
    --robust-enriched "${PREP_PREFIX}_directional_robust_enriched_terms.tsv" \
    --go-obo "$GO_OBO" \
    --kegg-ko-list "$KEGG_KO_LIST" \
    --kegg-pathway-list "$KEGG_PATHWAY_LIST" \
    --top-go-themes-per-ontology 10 \
    --top-non-go-per-database 30 \
    --output-prefix "$REDUCE_PREFIX"

prep_status=$(awk -F '\t' '$1=="Status" {print $2}' "${PREP_PREFIX}_run_qc.tsv")
reduce_status=$(awk -F '\t' '$1=="Status" {print $2}' "${REDUCE_PREFIX}_run_qc.tsv")
echo "Directional input status: $prep_status"
echo "Term reduction status:     $reduce_status"
if [[ "$prep_status" != PASS || "$reduce_status" != PASS ]]; then
    echo "ERROR: function term reduction requires review." >&2
    exit 1
fi
echo "Completed. Review:"
echo "  ${PREP_PREFIX}_run_qc.tsv"
echo "  ${PREP_PREFIX}_directional_counts.tsv"
echo "  ${REDUCE_PREFIX}_run_qc.tsv"
echo "  ${REDUCE_PREFIX}_term_mapping_qc.tsv"
echo "  ${REDUCE_PREFIX}_go_slim_top_themes.tsv"
echo "  ${REDUCE_PREFIX}_top_non_go_terms.tsv"
