#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
SCRIPT="${BASE}/intron_analysis/origin/plot_50species_intron_length_phylogeny.py"
INTRON_TABLE="${INTRON_TABLE:-${BASE}/intron_analysis/origin_50species/step1_intron_detail/All_50_species_intron_detail.tsv}"
TREE="${TREE:-${BASE}/intron_analysis/origin_50species/step11_asr_inputs/SpeciesTree_50species_Drer_rooted_renamed.nwk}"
SPECIES_META="${SPECIES_META:-${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/origin_50species/step18_intron_length_figure}"
PREFIX="${OUTDIR}/Figure_50species_intron_length_phylogeny_v1"

for file in "${SCRIPT}" "${INTRON_TABLE}" "${TREE}" "${SPECIES_META}"; do
  [[ -s "${file}" ]] || { echo "ERROR: missing or empty input: ${file}" >&2; exit 1; }
done
mkdir -p "${OUTDIR}"

python3 "${SCRIPT}" \
  --intron-table "${INTRON_TABLE}" \
  --tree "${TREE}" \
  --species-meta "${SPECIES_META}" \
  --output-prefix "${PREFIX}" \
  --expected-species 50 \
  --xmin 20 \
  --xmax 10000 \
  --bins 360

echo "Completed: ${PREFIX}.pdf"
echo "Review:    ${PREFIX}_run_qc.tsv"
