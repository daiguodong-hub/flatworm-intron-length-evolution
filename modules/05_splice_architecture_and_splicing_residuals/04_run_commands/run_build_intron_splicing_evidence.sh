#!/usr/bin/env bash
set -euo pipefail

SCRIPT="${HOME}/Analysis/intron_analysis/peak_mechanism/build_intron_splicing_evidence_matrix.py"
INTRON_TABLE="${HOME}/Analysis/intron_analysis/origin/step1_intron_infor/All_species_intron_detail_updated2.tsv"
MAPPING_DIR="${HOME}/Analysis/data/RNA-seq/rnaseq_star_mapping_v2"
OUTDIR="${HOME}/Analysis/data/RNA-seq/intron_splicing_evidence_v1"

mkdir -p "${OUTDIR}"

python3 "${SCRIPT}" \
  --intron-table "${INTRON_TABLE}" \
  --mapping-manifest "${MAPPING_DIR}/All_species_RNAseq_star_mapping_manifest.tsv" \
  --mapping-qc "${MAPPING_DIR}/All_species_RNAseq_star_mapping_qc.tsv" \
  --outdir "${OUTDIR}" \
  --samtools samtools \
  --samtools-threads 8 \
  --anchor 8 \
  --peak34-low 30 \
  --peak34-high 39 \
  --peak73-low 68 \
  --peak73-high 78 \
  --resume
