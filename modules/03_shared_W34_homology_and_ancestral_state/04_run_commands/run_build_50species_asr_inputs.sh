#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
STEP8="${STEP8:-${BASE}/intron_analysis/origin_50species/step8_focal_peak_sites}"
STEP10="${STEP10:-${BASE}/intron_analysis/origin_50species/step10_peak_site_overlaps}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/origin_50species/step11_asr_inputs}"
SPECIES_META="${SPECIES_META:-${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv}"
SCRIPT="${SCRIPT:-${BASE}/intron_analysis/origin/build_50species_asr_inputs.py}"
REROOT_SCRIPT="${REROOT_SCRIPT:-${BASE}/intron_analysis/origin/rename_and_reroot_species_tree.py}"
TREE_SEARCH_ROOT="${TREE_SEARCH_ROOT:-${BASE}/OrthoFinder/result3}"
PREFIX="${OUTDIR}/All_50_species_intron_asr"

MAIN_SITES="${STEP10}/All_50_species_main_site_manifest.tsv"
STRICT_SITES="${STEP10}/All_50_species_all_strict_site_manifest.tsv"
STATE_MATRIX="${STEP8}/All_50_species_focal_peak_species_state_matrix.tsv"
MEDIAN_MATRIX="${STEP8}/All_50_species_focal_peak_species_median_matrix.tsv"

mkdir -p "${OUTDIR}"

if [[ -z "${TREE:-}" ]]; then
  mapfile -t TREE_CANDIDATES < <(
    find "${TREE_SEARCH_ROOT}" -type f -name 'SpeciesTree_rooted.txt' -print | sort
  )
  if [[ "${#TREE_CANDIDATES[@]}" -ne 1 ]]; then
    echo "ERROR: expected exactly one SpeciesTree_rooted.txt under ${TREE_SEARCH_ROOT}, found ${#TREE_CANDIDATES[@]}." >&2
    printf '  %s\n' "${TREE_CANDIDATES[@]:-NONE}" >&2
    echo "Set TREE=/absolute/path/SpeciesTree_rooted.txt and rerun." >&2
    exit 1
  fi
  TREE="${TREE_CANDIDATES[0]}"
fi

for path in \
  "${SCRIPT}" "${REROOT_SCRIPT}" "${TREE}" "${SPECIES_META}" \
  "${MAIN_SITES}" "${STRICT_SITES}" "${STATE_MATRIX}" "${MEDIAN_MATRIX}"
do
  if [[ ! -s "${path}" ]]; then
    echo "ERROR: missing or empty required file: ${path}" >&2
    exit 1
  fi
done

NORMAL_TREE="${OUTDIR}/SpeciesTree_50species_Drer_rooted_renamed.nwk"
TREE_QC="${OUTDIR}/SpeciesTree_50species_Drer_rooted_renamed_qc.tsv"

python3 "${REROOT_SCRIPT}" \
  --input-tree "${TREE}" \
  --output-tree "${NORMAL_TREE}" \
  --species-meta "${SPECIES_META}" \
  --outgroup Drer \
  --monophyly-groups Cestoda,Trematoda,Nematoda,Monogenea,Macrostomorpha \
  --report "${TREE_QC}"

python3 "${SCRIPT}" \
  --main-sites "${MAIN_SITES}" \
  --all-strict-sites "${STRICT_SITES}" \
  --state-matrix "${STATE_MATRIX}" \
  --median-matrix "${MEDIAN_MATRIX}" \
  --species-meta "${SPECIES_META}" \
  --tree "${NORMAL_TREE}" \
  --out-prefix "${PREFIX}" \
  --outgroup Drer \
  --seed 20260908

echo "Completed. Review these files before running IQ-TREE:"
echo "  ${PREFIX}_run_qc.tsv"
echo "  ${PREFIX}_input_qc.tsv"
echo "  ${PREFIX}_class_counts.tsv"
echo "  ${PREFIX}_node_map.tsv"
echo "  ${TREE_QC}"
