#!/usr/bin/env bash
set -euo pipefail

BASE="${HOME}/Analysis"
PROGRAM="${PROGRAM:-${BASE}/intron_analysis/peak_mechanism/prepare_50species_peak_window_function_inputs.py}"
INTRONS="${INTRONS:-${BASE}/intron_analysis/origin_50species/step2_aa_position/All_50_species_intron_AA_position.tsv}"
METADATA="${METADATA:-${BASE}/intron_analysis/new_flatworm_genomes/species_group_50.tsv}"
PROTEOME_DIR="${PROTEOME_DIR:-${BASE}/data/pro_filter/protein_for_orthofinder_50species_v2}"
ORTHOFINDER_ROOT="${ORTHOFINDER_ROOT:-${BASE}/OrthoFinder/result3}"
OUTDIR="${OUTDIR:-${BASE}/intron_analysis/peak_mechanism_50species/peak_window_biological_significance/step1_function_inputs_v1}"
PREFIX="${OUTDIR}/All_50_species_peak_window_function_inputs"

for required in "$PROGRAM" "$INTRONS" "$METADATA"; do
    [[ -s "$required" ]] || { echo "ERROR: missing or empty required file: $required" >&2; exit 1; }
done
[[ -d "$PROTEOME_DIR" ]] || { echo "ERROR: proteome directory not found: $PROTEOME_DIR" >&2; exit 1; }

if [[ -n "${ORTHOGROUPS:-}" ]]; then
    og="$ORTHOGROUPS"
else
    mapfile -t candidates < <(find "$ORTHOFINDER_ROOT" -type f -path '*/Orthogroups/Orthogroups.tsv' -print | sort)
    if [[ ${#candidates[@]} -ne 1 ]]; then
        echo "ERROR: expected exactly one Orthogroups.tsv under $ORTHOFINDER_ROOT; found ${#candidates[@]}" >&2
        printf '  %s\n' "${candidates[@]:-none}" >&2
        echo "Set ORTHOGROUPS=/exact/path/Orthogroups.tsv and rerun." >&2
        exit 1
    fi
    og="${candidates[0]}"
fi
[[ -s "$og" ]] || { echo "ERROR: missing Orthogroups.tsv: $og" >&2; exit 1; }

if [[ -e "${PREFIX}_run_qc.tsv" ]]; then
    echo "ERROR: output already exists: ${PREFIX}_run_qc.tsv" >&2
    echo "Use a fresh OUTDIR or remove only the failed output directory after inspection." >&2
    exit 1
fi
mkdir -p "$OUTDIR"

echo "Intron table:       $INTRONS"
echo "Species metadata:   $METADATA"
echo "Proteome directory: $PROTEOME_DIR"
echo "Orthogroups:        $og"
echo "Output directory:   $OUTDIR"

python3 "$PROGRAM" \
    --introns "$INTRONS" \
    --species-metadata "$METADATA" \
    --proteome-dir "$PROTEOME_DIR" \
    --orthogroups "$og" \
    --output-prefix "$PREFIX"

echo "Completed. Review:"
echo "  ${PREFIX}_run_qc.tsv"
echo "  ${PREFIX}_species_test_counts.tsv"
echo "  ${PREFIX}_conflicts.tsv"
