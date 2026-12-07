#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
ORIGIN="${BASE}/intron_analysis/peak_mechanism"
COEVO="${BASE}/intron_analysis/peak_mechanism_50species/spliceosome_coevolution"
PROGRAM="${PROGRAM:-${ORIGIN}/audit_sf3b1_residue_timing.py}"
STANDARD="${COEVO}/step4_standard_protein_sets/All_50_species_priority_spliceosome_standard_sets_dataset_manifest.tsv"
CANDIDATES="${COEVO}/step9_lineage_residue_screen/All_50_species_priority_spliceosome_lineage_residues_scope_concordant_candidates.tsv"
DOMAINS="${COEVO}/step10_domain_mapping/All_50_species_spliceosome_domain_candidate_mapping.tsv"
SPECIES_META="${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv"
OUTDIR="${OUTDIR:-${COEVO}/step12_sf3b1_residue_timing}"
PREFIX="${OUTDIR}/All_50_species_SF3B1_residue_timing"

for path in "$PROGRAM" "$STANDARD" "$CANDIDATES" "$DOMAINS" "$SPECIES_META"; do
  [[ -s "$path" ]] || { echo "ERROR: missing or empty input: $path" >&2; exit 1; }
done
if compgen -G "${PREFIX}_*.tsv" >/dev/null; then
  echo "ERROR: output prefix already exists; select a fresh OUTDIR" >&2
  exit 1
fi
mkdir -p "$OUTDIR"
python3 "$PROGRAM" \
  --candidates "$CANDIDATES" \
  --dataset-manifest "$STANDARD" \
  --species-meta "$SPECIES_META" \
  --domain-mapping "$DOMAINS" \
  --out-prefix "$PREFIX"
echo "DONE: $OUTDIR" >&2
