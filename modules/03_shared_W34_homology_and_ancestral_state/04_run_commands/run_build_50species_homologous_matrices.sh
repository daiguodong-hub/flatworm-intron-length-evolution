#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
STEP4="${STEP4:-${BASE}/intron_analysis/origin_50species/step4_homologous_sites}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/origin_50species/step6_homologous_matrices}"
MAIN_SCRIPT="${MAIN_SCRIPT:-${BASE}/intron_analysis/origin/step5_alignment_positon/build_homologous_intron_matrix.py}"
QC_SCRIPT="${QC_SCRIPT:-${BASE}/intron_analysis/new_flatworm_genomes/summarize_50species_homologous_matrices.py}"
INPUT="${STEP4}/All_50_species_homologous_intron_long.tsv"
PREFIX="${OUTDIR}/All_50_species"
DB="${PREFIX}_homologous_matrix.sqlite"

mkdir -p "${OUTDIR}"

if [[ ! -s "${MAIN_SCRIPT}" ]]; then
  mapfile -t candidates < <(
    find "${BASE}/intron_analysis" -type f \
      -name build_homologous_intron_matrix.py -print
  )
  if [[ ${#candidates[@]} -eq 1 ]]; then
    MAIN_SCRIPT="${candidates[0]}"
  else
    echo "ERROR: expected exactly one build_homologous_intron_matrix.py; found ${#candidates[@]}" >&2
    printf '  %s\n' "${candidates[@]:-none}" >&2
    echo "Set MAIN_SCRIPT=/exact/path and rerun." >&2
    exit 1
  fi
fi

for path in "${INPUT}" "${MAIN_SCRIPT}" "${QC_SCRIPT}"; do
  if [[ ! -s "${path}" ]]; then
    echo "ERROR: missing or empty required file: ${path}" >&2
    exit 1
  fi
done

echo "Homologous-intron table: ${INPUT}"
echo "Matrix builder:           ${MAIN_SCRIPT}"
echo "Output prefix:            ${PREFIX}"

python3 "${MAIN_SCRIPT}" \
  --input "${INPUT}" \
  --out-prefix "${PREFIX}" \
  --db "${DB}" \
  --missing-value NA \
  --rebuild-db

python3 "${QC_SCRIPT}" --prefix "${PREFIX}"

echo "Completed. Review ${PREFIX}_homologous_matrices_run_qc.tsv"
