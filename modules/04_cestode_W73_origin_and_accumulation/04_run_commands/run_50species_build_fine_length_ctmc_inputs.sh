#!/usr/bin/env bash
set -euo pipefail

# Build and compress six-state fine-length matrices for both the BALANCED main
# dataset and the STRICT sensitivity dataset.
# States: A, S(<30), 34(30-39), M(40-67), 73(68-78), L(>78).

BASE="${HOME}/Analysis"
ORIGIN="${BASE}/intron_analysis/origin"
ORIGIN50="${BASE}/intron_analysis/origin_50species"
JOINT_DIR="${JOINT_DIR:-${ORIGIN50}/step14_ctmc_joint_states}"
PATTERN4_DIR="${PATTERN4_DIR:-${ORIGIN50}/step15_ctmc_pattern_inputs}"
DET_DIR="${DET_DIR:-${ORIGIN50}/step5_determinability}"
OUTDIR="${OUTDIR:-${ORIGIN50}/step17_fine_ctmc_inputs}"
PYTHON="${PYTHON:-python3}"

BUILD_SCRIPT="${BUILD_SCRIPT:-${ORIGIN}/build_fine_intron_length_state_matrix.py}"
PREPARE_SCRIPT="${PREPARE_SCRIPT:-${ORIGIN}/prepare_fine_state_ctmc_inputs.py}"
SPECIES_META="${SPECIES_META:-${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv}"
DETERMINABILITY="${DETERMINABILITY:-${DET_DIR}/All_50_species_determinability_state_matrix.tsv}"

JOINT_PREFIX="${JOINT_DIR}/All_50_species_ctmc_unbiased_joint"
LENGTH_DB="${LENGTH_DB:-${JOINT_PREFIX}_length_index.sqlite}"
BALANCED_MATRIX="${BALANCED_MATRIX:-${JOINT_PREFIX}_balanced_matrix.tsv}"
STRICT_MATRIX="${STRICT_MATRIX:-${JOINT_PREFIX}_strict_matrix.tsv}"
BALANCED_TIPS="${BALANCED_TIPS:-${PATTERN4_DIR}/All_50_species_ctmc_balanced_tip_order.tsv}"
STRICT_TIPS="${STRICT_TIPS:-${PATTERN4_DIR}/All_50_species_ctmc_strict_tip_order.tsv}"

BAL_FINE_PREFIX="${OUTDIR}/All_50_species_fine_balanced"
STR_FINE_PREFIX="${OUTDIR}/All_50_species_fine_strict"
BAL_PATTERN_PREFIX="${OUTDIR}/All_50_species_fine_ctmc_balanced"
STR_PATTERN_PREFIX="${OUTDIR}/All_50_species_fine_ctmc_strict"

for path in \
    "$BUILD_SCRIPT" "$PREPARE_SCRIPT" "$SPECIES_META" "$DETERMINABILITY" \
    "$LENGTH_DB" "$BALANCED_MATRIX" "$STRICT_MATRIX" \
    "$BALANCED_TIPS" "$STRICT_TIPS"
do
    [[ -s "$path" ]] || {
        echo "ERROR: missing or empty required file: $path" >&2
        exit 1
    }
done

"$PYTHON" - <<'PY'
import sqlite3
print("Python SQLite", sqlite3.sqlite_version)
PY

species_n=$(awk -F '\t' 'NR>1 && $1!="" {n++} END {print n+0}' "$SPECIES_META")
balanced_n=$(awk 'END {print NR-1}' "$BALANCED_MATRIX")
strict_n=$(awk 'END {print NR-1}' "$STRICT_MATRIX")

[[ "$species_n" -eq 50 ]] || {
    echo "ERROR: expected 50 species; found $species_n" >&2
    exit 1
}
[[ "$balanced_n" -eq 649966 ]] || {
    echo "ERROR: expected 649966 BALANCED sites; found $balanced_n" >&2
    exit 1
}
[[ "$strict_n" -eq 581103 ]] || {
    echo "ERROR: expected 581103 STRICT sites; found $strict_n" >&2
    exit 1
}

if [[ -e "$OUTDIR" ]] && find "$OUTDIR" -mindepth 1 -print -quit 2>/dev/null | grep -q .; then
    echo "ERROR: output directory is not empty: $OUTDIR" >&2
    echo "Inspect existing files, or set OUTDIR to a new directory." >&2
    exit 1
fi
mkdir -p "$OUTDIR"

printf 'Input\tPath_or_value\n'
printf 'Length_database\t%s\n' "$LENGTH_DB"
printf 'BALANCED_sites\t%s\n' "$balanced_n"
printf 'STRICT_sites\t%s\n' "$strict_n"
printf 'Species\t%s\n' "$species_n"
printf 'Peak_34_window\t30-39\n'
printf 'Peak_73_window\t68-78\n'
printf 'Fine_states\tA,S,34,M,73,L\n'
printf 'Cell_consensus\t0.70\n'

echo "[1/4] Building BALANCED fine-length matrix"
"$PYTHON" "$BUILD_SCRIPT" \
    --strict-matrix "$BALANCED_MATRIX" \
    --length-db "$LENGTH_DB" \
    --species-meta "$SPECIES_META" \
    --out-prefix "$BAL_FINE_PREFIX" \
    --peak34-low 30 \
    --peak34-high 39 \
    --peak73-low 68 \
    --peak73-high 78 \
    --cell-consensus 0.70 \
    --progress-every 100000

echo "[2/4] Compressing BALANCED fine-state patterns"
"$PYTHON" "$PREPARE_SCRIPT" \
    --fine-matrix "${BAL_FINE_PREFIX}_fine_matrix.tsv" \
    --determinability-matrix "$DETERMINABILITY" \
    --tip-order "$BALANCED_TIPS" \
    --out-prefix "$BAL_PATTERN_PREFIX" \
    --progress-every 100000

echo "[3/4] Building STRICT fine-length matrix"
"$PYTHON" "$BUILD_SCRIPT" \
    --strict-matrix "$STRICT_MATRIX" \
    --length-db "$LENGTH_DB" \
    --species-meta "$SPECIES_META" \
    --out-prefix "$STR_FINE_PREFIX" \
    --peak34-low 30 \
    --peak34-high 39 \
    --peak73-low 68 \
    --peak73-high 78 \
    --cell-consensus 0.70 \
    --progress-every 100000

echo "[4/4] Compressing STRICT fine-state patterns"
"$PYTHON" "$PREPARE_SCRIPT" \
    --fine-matrix "${STR_FINE_PREFIX}_fine_matrix.tsv" \
    --determinability-matrix "$DETERMINABILITY" \
    --tip-order "$STRICT_TIPS" \
    --out-prefix "$STR_PATTERN_PREFIX" \
    --progress-every 100000

echo "PASS: 50-species BALANCED and STRICT fine-length CTMC inputs completed."
echo "Review: ${BAL_FINE_PREFIX}_run_qc.tsv"
echo "Review: ${BAL_PATTERN_PREFIX}_run_qc.tsv"
echo "Review: ${STR_FINE_PREFIX}_run_qc.tsv"
echo "Review: ${STR_PATTERN_PREFIX}_run_qc.tsv"
