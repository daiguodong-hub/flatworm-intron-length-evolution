#!/usr/bin/env bash
set -euo pipefail

# Audit six RNA-seq references, then build splice-aware STAR indices
# sequentially. Egra is mapped only to EgG1.
# Usage:
#   bash build_star_reference_indices.sh [GENOME_DIR] [GFF_DIR] [OUTPUT_DIR]

GENOME_DIR="${1:-$HOME/Analysis/data/genome}"
GFF_DIR="${2:-$HOME/Analysis/data/gff}"
OUTDIR="${3:-$HOME/Analysis/data/RNA-seq/rnaseq_star_references_v1}"
THREADS="${THREADS:-24}"
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PREP_DIR="$OUTDIR/reference_qc"
INDEX_ROOT="$OUTDIR/star_indices"
INDEX_QC="$OUTDIR/All_species_RNAseq_star_index_run_qc.tsv"

for cmd in STAR python3 awk find grep tee; do
    command -v "$cmd" >/dev/null 2>&1 || {
        echo "ERROR: required command not found: $cmd" >&2
        exit 1
    }
done

[[ -s "$SCRIPT_DIR/prepare_rnaseq_star_references.py" ]] || {
    echo "ERROR: companion script not found: $SCRIPT_DIR/prepare_rnaseq_star_references.py" >&2
    exit 1
}

if [[ -d "$OUTDIR" ]] && find "$OUTDIR" -type f -print -quit | grep -q .; then
    echo "ERROR: output directory already contains files: $OUTDIR" >&2
    echo "Use a new output directory name for a fresh run." >&2
    exit 1
fi
mkdir -p "$PREP_DIR" "$INDEX_ROOT"

python3 "$SCRIPT_DIR/prepare_rnaseq_star_references.py" \
    --genome-dir "$GENOME_DIR" \
    --gff-dir "$GFF_DIR" \
    --output-dir "$PREP_DIR" \
    2>&1 | tee "$OUTDIR/prepare_rnaseq_star_references.log"

MANIFEST="$PREP_DIR/All_species_RNAseq_star_reference_manifest.tsv"
printf 'Reference_code\tIndex_directory\tGenome_file_present\tSA_present\tSAindex_present\tChrName_present\tGenomeParameters_present\tStatus\n' > "$INDEX_QC"

while IFS=$'\t' read -r group rna_code ref_code role genome gff parent_tag genome_size sa_n sjdb status; do
    [[ "$ref_code" == "Reference_code" ]] && continue
    [[ "$status" == "PASS" ]] || {
        echo "ERROR: reference $ref_code did not pass input QC" >&2
        exit 1
    }
    index_dir="$INDEX_ROOT/$ref_code"
    mkdir -p "$index_dir"
    echo "Building STAR index: $ref_code | genome=$genome_size bp | SAindexNbases=$sa_n"
    STAR \
        --runMode genomeGenerate \
        --runThreadN "$THREADS" \
        --genomeDir "$index_dir" \
        --genomeFastaFiles "$genome" \
        --sjdbGTFfile "$gff" \
        --sjdbGTFfeatureExon exon \
        --sjdbGTFtagExonParentTranscript "$parent_tag" \
        --sjdbOverhang "$sjdb" \
        --genomeSAindexNbases "$sa_n" \
        >"$OUTDIR/${ref_code}.STAR_genomeGenerate.log" 2>&1

    genome_ok=0; sa_ok=0; saindex_ok=0; chr_ok=0; param_ok=0
    [[ -s "$index_dir/Genome" ]] && genome_ok=1
    [[ -s "$index_dir/SA" ]] && sa_ok=1
    [[ -s "$index_dir/SAindex" ]] && saindex_ok=1
    [[ -s "$index_dir/chrName.txt" ]] && chr_ok=1
    [[ -s "$index_dir/genomeParameters.txt" ]] && param_ok=1
    index_status="FAIL"
    if (( genome_ok && sa_ok && saindex_ok && chr_ok && param_ok )); then
        index_status="PASS"
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$ref_code" "$index_dir" "$genome_ok" "$sa_ok" "$saindex_ok" \
        "$chr_ok" "$param_ok" "$index_status" >> "$INDEX_QC"
    [[ "$index_status" == "PASS" ]] || {
        echo "ERROR: incomplete STAR index for $ref_code" >&2
        exit 1
    }
done < "$MANIFEST"

N_PASS=$(awk -F'\t' 'NR>1 && $8=="PASS" {n++} END {print n+0}' "$INDEX_QC")
[[ "$N_PASS" -eq 6 ]] || {
    echo "ERROR: expected 6 complete STAR indices, found $N_PASS" >&2
    exit 1
}

echo "SUCCESS: all 6 STAR reference indices were built."
echo "Index QC: $INDEX_QC"
