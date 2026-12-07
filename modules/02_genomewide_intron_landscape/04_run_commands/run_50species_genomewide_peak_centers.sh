#!/usr/bin/env bash
set -euo pipefail

# Genome-wide peak-center and peak-width analysis for the definitive
# 50-species intron-detail table.

ROOT="${HOME}/Analysis/intron_analysis"
SCRIPT_DIR="${ROOT}/peak_mechanism"
INTRON_DETAIL="${ROOT}/origin_50species/step1_intron_detail/All_50_species_intron_detail.tsv"
SPECIES_META="${ROOT}/new_flatworm_genomes/species_group_50.tsv"
VALIDATION_BLOCKS="${SCRIPT_DIR}/sequence_validation_blocks_50.tsv"
PROGRAM="${SCRIPT_DIR}/analyze_50species_genomewide_peak_centers.py"
OUTDIR="${ROOT}/peak_mechanism_50species/genomewide_peak_centers_v1"
PREFIX="${OUTDIR}/All_50_species_genomewide_peak_centers"

for path in \
  "${INTRON_DETAIL}" \
  "${SPECIES_META}" \
  "${VALIDATION_BLOCKS}" \
  "${PROGRAM}"
do
  if [[ ! -s "${path}" ]]; then
    echo "ERROR: missing or empty required file: ${path}" >&2
    exit 1
  fi
done

mkdir -p "${OUTDIR}"

python3 "${PROGRAM}" \
  --intron-detail "${INTRON_DETAIL}" \
  --species-meta "${SPECIES_META}" \
  --validation-blocks "${VALIDATION_BLOCKS}" \
  --global-low 20 \
  --global-high 120 \
  --smooth-sigma 1.5 \
  --sensitivity-sigmas 1.0,1.5,2.0 \
  --bootstrap "${BOOTSTRAP:-5000}" \
  --seed 20260914 \
  --expected-species 50 \
  --expected-cestoda 19 \
  --expected-trematoda 11 \
  --out-prefix "${PREFIX}"

echo "Genome-wide peak-center analysis complete: ${OUTDIR}"
