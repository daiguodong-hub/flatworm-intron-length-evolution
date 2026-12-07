#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
SCRIPT_DIR="${BASE}/intron_analysis/peak_mechanism"
COEVO="${BASE}/intron_analysis/peak_mechanism_50species/spliceosome_coevolution"
INPUT_DIR="${COEVO}/step13_sf3b1_structure_ml_validation"
OUTDIR="${OUTDIR:-${COEVO}/step14_sf3b1_tier1_3d_contacts}"
PREFIX="${OUTDIR}/All_50_species_SF3B1_tier1_3d_contacts"
PROGRAM="${SCRIPT_DIR}/audit_sf3b1_tier1_3d_contacts.py"
CANDIDATES="${INPUT_DIR}/All_50_species_SF3B1_structure_ml_validation_Drer_rooted_results_integrated_candidates.tsv"
PDB_IDS=(7Q4O 5ZYA 5IFE)

for path in "$PROGRAM" "$CANDIDATES"; do
  [[ -s "$path" ]] || { echo "ERROR: missing or empty input: $path" >&2; exit 1; }
done
command -v python3 >/dev/null 2>&1 || { echo "ERROR: python3 not found" >&2; exit 1; }
command -v curl >/dev/null 2>&1 || { echo "ERROR: curl not found" >&2; exit 1; }
if compgen -G "${PREFIX}_*.tsv" >/dev/null; then
  echo "ERROR: output prefix already exists; use a fresh OUTDIR" >&2
  exit 1
fi
mkdir -p "${OUTDIR}/pdb"

PDB_PATHS=()
for pdb_id in "${PDB_IDS[@]}"; do
  path="${OUTDIR}/pdb/${pdb_id}.pdb"
  if [[ ! -s "$path" ]]; then
    echo "Downloading ${pdb_id}" >&2
    curl --fail --location --retry 4 --retry-delay 5 \
      "https://files.rcsb.org/download/${pdb_id}.pdb" -o "${path}.part"
    mv "${path}.part" "$path"
  fi
  grep -q '^ATOM' "$path" || { echo "ERROR: invalid PDB file: $path" >&2; exit 1; }
  PDB_PATHS+=("$path")
done

python3 "$PROGRAM" \
  --candidates "$CANDIDATES" \
  --pdb "${PDB_PATHS[@]}" \
  --out-prefix "$PREFIX"

echo "DONE: $OUTDIR" >&2
echo "Review: ${PREFIX}_run_qc.tsv" >&2
