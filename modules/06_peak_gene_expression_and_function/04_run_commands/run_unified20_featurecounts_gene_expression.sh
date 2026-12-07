#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
SCRIPT_DIR="${BASE}/intron_analysis/peak_mechanism"
BUILD_SCRIPT="${BUILD_SCRIPT:-${SCRIPT_DIR}/build_featurecounts_gene_expression_matrix.py}"
MAPPING_DIR="${MAPPING_DIR:-${BASE}/data/RNA-seq/rnaseq_unified20_star_mapping_v1}"
ANNOT_DIR="${ANNOT_DIR:-${BASE}/data/RNA-seq/rnaseq_unified20_featurecounts_annotation_v1}"
OUTDIR="${OUTDIR:-${BASE}/data/RNA-seq/rnaseq_unified20_featurecounts_expression_v1}"
MANIFEST="${MAPPING_DIR}/All_species_RNAseq_unified20_star_mapping_manifest.tsv"
MAPPING_QC="${MAPPING_DIR}/All_species_RNAseq_unified20_star_mapping_qc.tsv"
ANNOT_PREFIX="${ANNOT_DIR}/All_50_species_RNAseq_unified20_featurecounts_annotation"
ANNOT_QC="${ANNOT_PREFIX}_reference_qc.tsv"
GENE_LENGTHS="${ANNOT_PREFIX}_gene_lengths.tsv"
COUNTS_DIR="${OUTDIR}/per_library_counts"
PREFIX="${PREFIX:-All_50_species_RNAseq_unified20_featurecounts_expression}"
THREADS="${THREADS:-8}"

for cmd in python3 featureCounts samtools awk sort; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: required command not found: $cmd" >&2; exit 1; }
done
for path in "$BUILD_SCRIPT" "$MANIFEST" "$MAPPING_QC" "$ANNOT_QC" "$GENE_LENGTHS"; do
  [[ -s "$path" ]] || { echo "ERROR: missing or empty required file: $path" >&2; exit 1; }
done
[[ "$(awk 'END {print NR-1}' "$MANIFEST")" -eq 20 ]] || { echo "ERROR: expected 20 mapping rows" >&2; exit 1; }
[[ "$(awk -F '\t' '$1=="Run_status" {print $2}' "${ANNOT_PREFIX}_run_qc.tsv")" == PASS ]] || { echo "ERROR: annotation QC did not PASS" >&2; exit 1; }
if [[ -e "$OUTDIR" ]] && find "$OUTDIR" -mindepth 1 -print -quit 2>/dev/null | grep -q .; then
  echo "ERROR: output directory is not empty: $OUTDIR" >&2; exit 1
fi
mkdir -p "$COUNTS_DIR"

mapfile -t RECORDS < <(python3 - "$MANIFEST" "$MAPPING_QC" <<'PY'
import csv, re, sys
with open(sys.argv[1], encoding="utf-8-sig", newline="") as h:
    manifest=list(csv.DictReader(h, delimiter="\t"))
with open(sys.argv[2], encoding="utf-8-sig", newline="") as h:
    qc={x["Library"]:x for x in csv.DictReader(h, delimiter="\t")}
for x in manifest:
    lib=x["Library"].strip(); ref=x["Reference_code"].strip(); bam=x["Sorted_BAM"].strip()
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", lib):
        raise SystemExit(f"unsafe library ID: {lib}")
    inferred=qc[lib]["Inferred_library_strand"]
    strand={"unstranded":"0", "STAR_column3_dominant":"1", "STAR_column4_dominant":"2"}.get(inferred)
    if strand is None:
        raise SystemExit(f"unresolved strand for {lib}: {inferred}")
    print("\x1f".join([lib,ref,bam,strand]))
PY
)
[[ ${#RECORDS[@]} -eq 20 ]] || { echo "ERROR: expected 20 validated libraries" >&2; exit 1; }

N=0
for record in "${RECORDS[@]}"; do
  IFS=$'\x1f' read -r library reference bam strand <<< "$record"
  N=$((N+1))
  saf="${ANNOT_DIR}/saf/${reference}.gene_union.saf"
  output="${COUNTS_DIR}/${library}.featureCounts.txt"
  [[ -s "$saf" ]] || { echo "ERROR: missing SAF: $saf" >&2; exit 1; }
  [[ -s "$bam" ]] || { echo "ERROR: missing BAM: $bam" >&2; exit 1; }
  samtools quickcheck -v "$bam"
  echo "[$N/20] featureCounts: $library | $reference | strand=$strand"
  featureCounts \
    -T "$THREADS" \
    -F SAF -a "$saf" \
    -o "$output" \
    -p --countReadPairs -B -C \
    -Q 10 -s "$strand" \
    "$bam" \
    > "${COUNTS_DIR}/${library}.featureCounts.log" 2>&1
  [[ -s "$output" && -s "${output}.summary" ]] || { echo "ERROR: incomplete featureCounts output for $library" >&2; exit 1; }
done

echo "[21/21] Combining counts and calculating CPM/TPM"
python3 "$BUILD_SCRIPT" \
  --mapping-manifest "$MANIFEST" \
  --mapping-qc "$MAPPING_QC" \
  --annotation-qc "$ANNOT_QC" \
  --gene-lengths "$GENE_LENGTHS" \
  --counts-dir "$COUNTS_DIR" \
  --outdir "$OUTDIR" \
  --prefix "$PREFIX" \
  --expected-libraries 20

echo "DONE: $OUTDIR"
echo "Review: ${OUTDIR}/${PREFIX}_run_qc.tsv"
echo "Review: ${OUTDIR}/${PREFIX}_library_qc.tsv"

