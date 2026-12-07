#!/usr/bin/env bash
set -euo pipefail

# Edit these three paths if your directory names differ.
OLD_INTRON="${HOME}/Analysis/intron_analysis/origin/step1_intron_infor/All_species_intron_detail_updated2.tsv"
NEW_MANIFEST="${HOME}/Analysis/intron_analysis/new_flatworm_genomes/prepared_new_species_final_clean_v2/new_species_final_clean_manifest.tsv"
OUTDIR="${HOME}/Analysis/intron_analysis/origin_50species/step1_intron_detail"
SCRIPT="${HOME}/Analysis/intron_analysis/new_flatworm_genomes/prepare_50_species_intron_detail.py"

mkdir -p "${OUTDIR}"

python3 "${SCRIPT}" \
  --old-intron "${OLD_INTRON}" \
  --new-manifest "${NEW_MANIFEST}" \
  --outdir "${OUTDIR}" \
  > "${OUTDIR}/prepare_50_species_intron_detail.log" 2>&1

echo "Completed. Review:"
echo "  ${OUTDIR}/prepare_50_species_intron_detail_run_qc.tsv"
echo "  ${OUTDIR}/New7_species_intron_detail_species_qc.tsv"
echo "  ${OUTDIR}/New7_species_intron_detail_conflicts.tsv"
