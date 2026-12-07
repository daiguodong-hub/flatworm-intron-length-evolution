#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
SCRIPT_DIR="${BASE}/intron_analysis/peak_mechanism"
INPUT_DIR="${BASE}/intron_analysis/peak_mechanism_50species/spliceosome_coevolution/step4_standard_protein_sets"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/peak_mechanism_50species/spliceosome_coevolution/step5_fixed_topology_protein_rates}"
INPUT_MANIFEST="${INPUT_DIR}/All_50_species_priority_spliceosome_standard_sets_dataset_manifest.tsv"
OUT_PREFIX="${OUTDIR}/All_50_species_priority_spliceosome_fixed_topology_rates"
PROGRAM="${SCRIPT_DIR}/run_fixed_topology_protein_rates.py"
THREADS="${THREADS:-4}"
SEED="${SEED:-20260914}"
IQTREE_BIN="${IQTREE_BIN:-auto}"

for file in \
  "${PROGRAM}" \
  "${SCRIPT_DIR}/audit_priority_spliceosome_gene_trees.py" \
  "${INPUT_MANIFEST}"; do
  [[ -s "${file}" ]] || { echo "ERROR: missing or empty input: ${file}" >&2; exit 1; }
done

mkdir -p "${OUTDIR}"

args=(
  --dataset-manifest "${INPUT_MANIFEST}"
  --output-dir "${OUTDIR}"
  --output-prefix "${OUT_PREFIX}"
  --iqtree "${IQTREE_BIN}"
  --threads "${THREADS}"
  --seed "${SEED}"
)
[[ "${FORCE:-0}" == "1" ]] && args+=(--force)
[[ "${DRY_RUN:-0}" == "1" ]] && args+=(--dry-run)

python3 "${PROGRAM}" "${args[@]}"

echo "Completed: ${OUTDIR}"
echo "Review: ${OUT_PREFIX}_run_qc.tsv"
