#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
INPUT="${INPUT:-${BASE}/intron_analysis/origin_50species/step3_alignment_position_v2/All_50_species_intron_alignment_position.tsv}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/origin_50species/step4_homologous_sites}"
SITE_SCRIPT="${SITE_SCRIPT:-${BASE}/intron_analysis/origin/step5_alignment_positon/build_homologous_intron_sites.py}"
QC_SCRIPT="${QC_SCRIPT:-${BASE}/intron_analysis/new_flatworm_genomes/summarize_50species_homologous_sites.py}"
PREFIX="${OUTDIR}/All_50_species"
DB="${PREFIX}_homologous_site.sqlite"

mkdir -p "${OUTDIR}"
for f in "${INPUT}" "${SITE_SCRIPT}" "${QC_SCRIPT}"; do
  if [[ ! -s "${f}" ]]; then
    echo "ERROR: missing or empty input: ${f}" >&2
    exit 1
  fi
done

python3 "${SITE_SCRIPT}" \
  --input "${INPUT}" \
  --out-prefix "${PREFIX}" \
  --db "${DB}" \
  --rebuild-db

python3 "${QC_SCRIPT}" \
  --db "${DB}" \
  --outdir "${OUTDIR}" \
  --prefix All_50_species_homologous_sites

echo "Completed. Review ${OUTDIR}/All_50_species_homologous_sites_run_qc.tsv"
