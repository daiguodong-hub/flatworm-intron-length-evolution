#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
SCRIPT_DIR="${BASE}/intron_analysis/peak_mechanism"
OLD_MANIFEST="${OLD_MANIFEST:-${SCRIPT_DIR}/All_species_peak_mechanism_genome_manifest.tsv}"
NEW_MANIFEST="${NEW_MANIFEST:-${BASE}/intron_analysis/new_flatworm_genomes/prepared_new_species_final_clean_v2/new_species_final_clean_manifest.tsv}"
SPECIES_META="${SPECIES_META:-${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv}"
INTRON_AA="${INTRON_AA:-${BASE}/intron_analysis/origin_50species/step2_aa_position/All_50_species_intron_AA_position.tsv}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/peak_mechanism_50species/exact_splice_architecture_v1}"
PREFIX="${OUTDIR}/All_50_species_exact_peak_splice_architecture"

for p in "$OLD_MANIFEST" "$NEW_MANIFEST" "$SPECIES_META" "$INTRON_AA" \
         "${SCRIPT_DIR}/build_50species_peak_sequence_manifest.py" \
         "${SCRIPT_DIR}/extract_peak_intron_sequence_features.py" \
         "${SCRIPT_DIR}/analyze_exact_peak_splice_architecture.py"; do
  [[ -s "$p" ]] || { echo "ERROR: missing or empty required file: $p" >&2; exit 1; }
done
mkdir -p "$OUTDIR"

echo "[1/3] Building the validated 50-species genome manifest"
python3 "${SCRIPT_DIR}/build_50species_peak_sequence_manifest.py" \
  --old-manifest "$OLD_MANIFEST" --new-manifest "$NEW_MANIFEST" \
  --species-meta "$SPECIES_META" \
  --output "${OUTDIR}/All_50_species_peak_sequence_genome_manifest.tsv"

echo "[2/3] Extracting strand-aware intron sequences and splice features"
python3 "${SCRIPT_DIR}/extract_peak_intron_sequence_features.py" \
  --intron-aa "$INTRON_AA" \
  --manifest "${OUTDIR}/All_50_species_peak_sequence_genome_manifest.tsv" \
  --output-prefix "${OUTDIR}/All_50_species_peak_sequence" \
  --exon-flank 3 --donor-intron 12 --acceptor-intron 40 --emit-full-seq-max 120

echo "[3/3] Testing exact 34/73-bp architecture against adjacent lengths"
python3 "${SCRIPT_DIR}/analyze_exact_peak_splice_architecture.py" \
  --features "${OUTDIR}/All_50_species_peak_sequence_intron_sequence_features.tsv" \
  --output-prefix "$PREFIX" \
  --neighbor-radius 5 --min-target-n 20 --min-bin-n 5 --min-control-bins 4 \
  --bootstrap 20000 --seed 20260912

echo "PASS: review ${PREFIX}_run_qc.tsv and ${PREFIX}_primary_results.tsv"
