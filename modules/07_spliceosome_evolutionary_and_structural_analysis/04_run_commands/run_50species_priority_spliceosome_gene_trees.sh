#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
SCRIPT_DIR="${BASE}/intron_analysis/peak_mechanism"
AUDIT_DIR="${BASE}/intron_analysis/peak_mechanism_50species/spliceosome_coevolution/step1_orthogroup_audit"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/peak_mechanism_50species/spliceosome_coevolution/step2_priority_gene_trees}"
PREFIX="${OUTDIR}/All_50_species_priority_spliceosome_gene_trees"
SPECIES_META="${SPECIES_META:-${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv}"
CANDIDATES="${CANDIDATES:-${AUDIT_DIR}/All_50_species_spliceosome_orthogroup_audit_candidate_orthogroups.tsv}"
PROGRAM="${SCRIPT_DIR}/prepare_50species_spliceosome_gene_trees.py"

if [[ -z "${ORTHOGROUPS:-}" ]]; then
  mapfile -t FOUND < <(find "${BASE}/OrthoFinder/result3" -type f -path '*/Orthogroups/Orthogroups.tsv' -print 2>/dev/null | sort)
  if [[ ${#FOUND[@]} -ne 1 ]]; then
    echo "ERROR: found ${#FOUND[@]} Orthogroups.tsv files; set ORTHOGROUPS=/exact/path/Orthogroups.tsv" >&2
    printf '%s\n' "${FOUND[@]:-}" >&2
    exit 1
  fi
  ORTHOGROUPS="${FOUND[0]}"
fi

RESULTS_DIR="$(dirname "$(dirname "${ORTHOGROUPS}")")"
OG_SEQUENCES="${OG_SEQUENCES:-${RESULTS_DIR}/Orthogroup_Sequences}"

for path in "${ORTHOGROUPS}" "${OG_SEQUENCES}" "${SPECIES_META}" "${CANDIDATES}" "${PROGRAM}"; do
  [[ -e "${path}" ]] || { echo "ERROR: missing required input: ${path}" >&2; exit 1; }
done
command -v mafft >/dev/null 2>&1 || { echo "ERROR: mafft not found" >&2; exit 1; }
command -v "${IQTREE:-iqtree}" >/dev/null 2>&1 || { echo "ERROR: ${IQTREE:-iqtree} not found" >&2; exit 1; }

mkdir -p "${OUTDIR}/alignments" "${OUTDIR}/trees"

python3 "${PROGRAM}" \
  --candidate-orthogroups "${CANDIDATES}" \
  --orthogroups "${ORTHOGROUPS}" \
  --orthogroup-sequences "${OG_SEQUENCES}" \
  --species-meta "${SPECIES_META}" \
  --components SF3B1,SNRNP70,SF1,U2AF2 \
  --min-length-ratio 0.50 \
  --max-length-ratio 2.00 \
  --min-tree-sequences 20 \
  --output-dir "${OUTDIR}" \
  --output-prefix "${PREFIX}"

TREE_QC="${PREFIX}_tree_run_qc.tsv"
printf 'Component\tOrthogroup\tInput_sequences\tAlignment_file\tTrimmed_alignment\tTree_prefix\tStatus\n' > "${TREE_QC}"

while IFS=$'\t' read -r COMPONENT OG FASTA NSEQ NSP CEST TREM GROUPS_PRESENT READY; do
  [[ "${COMPONENT}" == "Component" ]] && continue
  if [[ "${READY}" != "YES" ]]; then
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${COMPONENT}" "${OG}" "${NSEQ}" NA NA NA SKIPPED_NOT_READY >> "${TREE_QC}"
    continue
  fi
  ALN="${OUTDIR}/alignments/${COMPONENT}.${OG}.mafft.faa"
  TRIM="${OUTDIR}/alignments/${COMPONENT}.${OG}.trimmed.faa"
  TREE_PREFIX="${OUTDIR}/trees/${COMPONENT}.${OG}"
  mafft --localpair --maxiterate 1000 --thread "${THREADS:-16}" "${FASTA}" > "${ALN}" 2> "${ALN}.log"
  if command -v trimal >/dev/null 2>&1; then
    trimal -in "${ALN}" -out "${TRIM}" -automated1 > "${TRIM}.log" 2>&1
  else
    cp "${ALN}" "${TRIM}"
    echo "trimAl unavailable; untrimmed MAFFT alignment copied" > "${TRIM}.log"
  fi
  "${IQTREE:-iqtree}" -s "${TRIM}" -m MFP -B "${UFBOOT:-1000}" --alrt "${ALRT:-1000}" -T "${THREADS:-16}" --prefix "${TREE_PREFIX}" > "${TREE_PREFIX}.run.log" 2>&1
  STATUS=PASS
  [[ -s "${TREE_PREFIX}.treefile" && -s "${TREE_PREFIX}.iqtree" ]] || STATUS=FAIL
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${COMPONENT}" "${OG}" "${NSEQ}" "${ALN}" "${TRIM}" "${TREE_PREFIX}" "${STATUS}" >> "${TREE_QC}"
done < "${PREFIX}_gene_tree_manifest.tsv"

EXPECTED_ROWS="$(awk 'END {n=NR-1; if (n<0) n=0; print n}' "${PREFIX}_gene_tree_manifest.tsv")"
OBSERVED_ROWS="$(awk 'END {n=NR-1; if (n<0) n=0; print n}' "${TREE_QC}")"
if [[ "${EXPECTED_ROWS}" -eq 0 || "${OBSERVED_ROWS}" -ne "${EXPECTED_ROWS}" ]]; then
  echo "ERROR: gene-tree loop processed ${OBSERVED_ROWS}/${EXPECTED_ROWS} manifest rows; inspect ${TREE_QC}" >&2
  exit 1
fi

if awk -F '\t' 'NR>1 && $7!="PASS" {bad=1} END{exit bad}' "${TREE_QC}"; then
  echo "Priority spliceosome gene trees complete: ${OUTDIR}"
else
  echo "ERROR: one or more gene trees failed; inspect ${TREE_QC}" >&2
  exit 1
fi
