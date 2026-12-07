#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
STEP8="${STEP8:-${BASE}/intron_analysis/origin_50species/step8_focal_peak_sites}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/origin_50species/step9_multi_outgroup_evidence}"
SPECIES_META="${SPECIES_META:-${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv}"
SCRIPT="${SCRIPT:-${BASE}/intron_analysis/origin/integrate_50species_multi_outgroup_evidence.py}"
PREFIX="${OUTDIR}/All_50_species"

ORIGIN_SITES="${STEP8}/All_50_species_focal_peak_origin_sites.tsv"
STATE_MATRIX="${STEP8}/All_50_species_focal_peak_species_state_matrix.tsv"
MEDIAN_MATRIX="${STEP8}/All_50_species_focal_peak_species_median_matrix.tsv"

mkdir -p "${OUTDIR}"

for path in "${SCRIPT}" "${SPECIES_META}" "${ORIGIN_SITES}" "${STATE_MATRIX}" "${MEDIAN_MATRIX}"; do
  if [[ ! -s "${path}" ]]; then
    echo "ERROR: missing or empty required file: ${path}" >&2
    exit 1
  fi
done

python3 "${SCRIPT}" \
  --origin-sites "${ORIGIN_SITES}" \
  --state-matrix "${STATE_MATRIX}" \
  --median-matrix "${MEDIAN_MATRIX}" \
  --species-meta "${SPECIES_META}" \
  --out-prefix "${PREFIX}" \
  --outgroup-groups Monogenea,Rhabditophora,Macrostomorpha,Annelida,Nematoda,Vertebrata \
  --close-groups Monogenea,Rhabditophora,Macrostomorpha \
  --distant-groups Annelida,Nematoda,Vertebrata \
  --group-consensus 0.70 \
  --absence-consensus 0.90 \
  --min-callable-fraction 0.50 \
  --min-callable-species 2

echo "Completed. Review:"
echo "  ${PREFIX}_multi_outgroup_run_qc.tsv"
echo "  ${PREFIX}_multi_outgroup_group_qc.tsv"
echo "  ${PREFIX}_multi_outgroup_hypothesis_counts.tsv"
echo "  ${PREFIX}_multi_outgroup_reclassification.tsv"
