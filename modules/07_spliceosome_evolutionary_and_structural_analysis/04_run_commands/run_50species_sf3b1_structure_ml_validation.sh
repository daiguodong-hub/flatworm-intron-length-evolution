#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
SCRIPT_DIR="${BASE}/intron_analysis/peak_mechanism"
COEVO="${BASE}/intron_analysis/peak_mechanism_50species/spliceosome_coevolution"
TIMING_DIR="${COEVO}/step12_sf3b1_residue_timing"
STANDARD="${COEVO}/step4_standard_protein_sets/All_50_species_priority_spliceosome_standard_sets_dataset_manifest.tsv"
SPECIES_META="${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv"
OUTDIR="${OUTDIR:-${COEVO}/step13_sf3b1_structure_ml_validation}"
PREFIX="${OUTDIR}/All_50_species_SF3B1_structure_ml_validation"
THREADS="${THREADS:-8}"
MODEL="${MODEL:-LG+F+G4}"
POSTERIOR_THRESHOLD="${POSTERIOR_THRESHOLD:-0.80}"
OUTGROUP="${OUTGROUP:-Drer}"
HUMAN_FASTA="${HUMAN_FASTA:-${OUTDIR}/uniprot_O75533.fasta}"

PREP="${SCRIPT_DIR}/prepare_sf3b1_structure_ml_inputs.py"
SUMMARIZE="${SCRIPT_DIR}/summarize_sf3b1_structure_ml_validation.py"
FEATURES="${SCRIPT_DIR}/sf3b1_human_curated_features.tsv"
FIXED="${TIMING_DIR}/All_50_species_SF3B1_residue_timing_lineage_fixed_residues.tsv"
EVENTS="${TIMING_DIR}/All_50_species_SF3B1_residue_timing_ancestral_change_events.tsv"
FUNCTION="${TIMING_DIR}/All_50_species_SF3B1_residue_timing_functional_region_mapping.tsv"

for path in "$PREP" "$SUMMARIZE" "$FEATURES" "$FIXED" "$EVENTS" "$FUNCTION" "$STANDARD" "$SPECIES_META"; do
  [[ -s "$path" ]] || { echo "ERROR: missing or empty input: $path" >&2; exit 1; }
done
for tool in python3 mafft iqtree; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: command not found: $tool" >&2; exit 1; }
done
if compgen -G "${PREFIX}_*.tsv" >/dev/null || [[ -e "${PREFIX}.state" ]]; then
  echo "ERROR: output prefix already exists; use a fresh OUTDIR" >&2
  exit 1
fi
mkdir -p "$OUTDIR"

echo "[1/5] Selecting strict candidates and naming focal ancestral nodes" >&2
python3 "$PREP" \
  --lineage-fixed "$FIXED" \
  --parsimony-events "$EVENTS" \
  --functional-mapping "$FUNCTION" \
  --dataset-manifest "$STANDARD" \
  --species-meta "$SPECIES_META" \
  --out-prefix "$PREFIX"

ALIGNMENT=$(awk -F '\t' '$1=="Alignment_FASTA"{print $2}' "${PREFIX}_analysis_parameters.tsv")
[[ -s "$ALIGNMENT" ]] || { echo "ERROR: SF3B1 alignment absent: $ALIGNMENT" >&2; exit 1; }

echo "[2/5] Obtaining canonical human SF3B1 O75533" >&2
if [[ ! -s "$HUMAN_FASTA" ]]; then
  command -v curl >/dev/null 2>&1 || { echo "ERROR: curl is unavailable; set HUMAN_FASTA to a local O75533 FASTA" >&2; exit 1; }
  curl --fail --location --retry 4 --retry-delay 5 \
    "https://rest.uniprot.org/uniprotkb/O75533.fasta" -o "$HUMAN_FASTA"
fi
HUMAN_NORMALIZED="${OUTDIR}/O75533_HUMAN_SF3B1.normalized.fasta"
awk 'BEGIN{seen=0} /^>/{if(seen++) exit; print ">O75533_HUMAN_SF3B1"; next} {print}' \
  "$HUMAN_FASTA" > "$HUMAN_NORMALIZED"
HUMAN_LEN=$(awk '!/^>/{gsub(/[[:space:]]/,""); n+=length($0)} END{print n+0}' "$HUMAN_NORMALIZED")
[[ "$HUMAN_LEN" -eq 1304 ]] || { echo "ERROR: O75533 sequence length is $HUMAN_LEN, expected 1304" >&2; exit 1; }

echo "[3/5] Mapping human coordinates onto the existing SF3B1 alignment" >&2
AUGMENTED="${PREFIX}_with_human.aligned.faa"
mafft --quiet --add "$HUMAN_NORMALIZED" "$ALIGNMENT" > "$AUGMENTED"

echo "[4/5] IQ-TREE empirical-Bayes ancestral reconstruction on fixed species topology" >&2
iqtree -s "$ALIGNMENT" -st AA -m "$MODEL" \
  -te "${PREFIX}_named_species_tree.nwk" -asr \
  -o "$OUTGROUP" \
  -T "$THREADS" --prefix "$PREFIX"
[[ -s "${PREFIX}.state" ]] || { echo "ERROR: IQ-TREE did not create ${PREFIX}.state" >&2; exit 1; }

echo "[5/5] Integrating human coordinates, curated sites and ML posterior states" >&2
python3 "$SUMMARIZE" \
  --strict-candidates "${PREFIX}_strict_candidates.tsv" \
  --node-map "${PREFIX}_node_map.tsv" \
  --human-alignment "$AUGMENTED" \
  --human-features "$FEATURES" \
  --ml-state "${PREFIX}.state" \
  --ml-tree "${PREFIX}.treefile" \
  --species-meta "$SPECIES_META" \
  --posterior-threshold "$POSTERIOR_THRESHOLD" \
  --iqtree-model "$MODEL" \
  --out-prefix "${PREFIX}_results"

echo "DONE: $OUTDIR" >&2
echo "Review: ${PREFIX}_results_run_qc.tsv" >&2
