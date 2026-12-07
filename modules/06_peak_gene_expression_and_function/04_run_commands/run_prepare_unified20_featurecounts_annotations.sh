#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
SCRIPT="${SCRIPT:-${BASE}/intron_analysis/peak_mechanism/prepare_unified20_featurecounts_annotations.py}"
MAPPING_DIR="${MAPPING_DIR:-${BASE}/data/RNA-seq/rnaseq_unified20_star_mapping_v1}"
MANIFEST="${MAPPING_DIR}/All_species_RNAseq_unified20_star_mapping_manifest.tsv"
GFF_DIR="${GFF_DIR:-${BASE}/data/gff}"
OUTDIR="${OUTDIR:-${BASE}/data/RNA-seq/rnaseq_unified20_featurecounts_annotation_v1}"
PREFIX="${PREFIX:-All_50_species_RNAseq_unified20_featurecounts_annotation}"

for cmd in python3 featureCounts; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: required command not found: $cmd" >&2; exit 1; }
done
for path in "$SCRIPT" "$MANIFEST"; do
  [[ -s "$path" ]] || { echo "ERROR: missing or empty required file: $path" >&2; exit 1; }
done
[[ "$(awk 'END {print NR-1}' "$MANIFEST")" -eq 20 ]] || {
  echo "ERROR: mapping manifest must contain 20 libraries" >&2; exit 1;
}
if [[ -e "$OUTDIR" ]] && find "$OUTDIR" -mindepth 1 -print -quit 2>/dev/null | grep -q .; then
  echo "ERROR: output directory is not empty: $OUTDIR" >&2; exit 1
fi
mkdir -p "$OUTDIR"

echo "featureCounts: $(featureCounts -v 2>&1 | tail -n 1)"
echo "[1/3] Resolving gene-transcript-feature hierarchies"
echo "[2/3] Building merged gene-level SAF annotations"
echo "[3/3] Auditing gene counts and union feature lengths"
python3 "$SCRIPT" \
  --mapping-manifest "$MANIFEST" \
  --gff-dir "$GFF_DIR" \
  --outdir "$OUTDIR" \
  --prefix "$PREFIX" \
  --expected-references 9 \
  --minimum-genes 500

echo "DONE: $OUTDIR"
echo "Review: ${OUTDIR}/${PREFIX}_run_qc.tsv"
echo "Review: ${OUTDIR}/${PREFIX}_reference_qc.tsv"

