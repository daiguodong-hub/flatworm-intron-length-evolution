#!/usr/bin/env bash
set -euo pipefail

# STAR two-pass alignment for the standardized unified 20-run clean manifest.
# Usage:
#   THREADS=24 SAMTOOLS_THREADS=8 SAMTOOLS_SORT_MEM=1G \
#     bash run_unified20_star_two_pass_mapping.sh CLEAN_MANIFEST INDEX_ROOT NEW_OUTPUT_DIR

CLEAN_MANIFEST="${1:?Provide unified20 fastp library manifest}"
INDEX_ROOT="${2:?Provide STAR index root}"
OUTDIR="${3:?Provide a new output directory}"
THREADS="${THREADS:-24}"
SAMTOOLS_THREADS="${SAMTOOLS_THREADS:-8}"
SAMTOOLS_SORT_MEM="${SAMTOOLS_SORT_MEM:-1G}"
RESUME="${RESUME:-0}"
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

ALIGN_ROOT="$OUTDIR/alignments"
MAP_MANIFEST="$OUTDIR/All_species_RNAseq_unified20_star_mapping_manifest.tsv"
MAP_QC="$OUTDIR/All_species_RNAseq_unified20_star_mapping_qc.tsv"
RUN_QC="$OUTDIR/All_species_RNAseq_unified20_star_mapping_run_qc.tsv"
PARAMETERS="$OUTDIR/All_species_RNAseq_unified20_star_mapping_parameters.tsv"

for cmd in STAR samtools python3 realpath find grep tee; do
    command -v "$cmd" >/dev/null 2>&1 || {
        echo "ERROR: required command not found: $cmd" >&2
        exit 1
    }
done
[[ -s "$CLEAN_MANIFEST" ]] || { echo "ERROR: missing clean manifest: $CLEAN_MANIFEST" >&2; exit 1; }
[[ -d "$INDEX_ROOT" ]] || { echo "ERROR: missing STAR index root: $INDEX_ROOT" >&2; exit 1; }
[[ -s "$SCRIPT_DIR/summarize_star_mapping_qc.py" ]] || {
    echo "ERROR: missing companion script: $SCRIPT_DIR/summarize_star_mapping_qc.py" >&2
    exit 1
}
if [[ -e "$OUTDIR" ]] && find "$OUTDIR" -mindepth 1 -print -quit 2>/dev/null | grep -q . && [[ "$RESUME" != "1" ]]; then
    echo "ERROR: output directory is not empty: $OUTDIR" >&2
    echo "Set RESUME=1 to verify completed libraries and continue an interrupted run." >&2
    exit 1
fi

soft_nofile=$(ulimit -Sn)
if [[ "$soft_nofile" =~ ^[0-9]+$ ]] && (( soft_nofile < 65535 )); then
    ulimit -Sn 65535
fi
mkdir -p "$ALIGN_ROOT"

printf 'Parameter\tValue\n' > "$PARAMETERS"
printf 'Input_manifest\t%s\n' "$(realpath "$CLEAN_MANIFEST")" >> "$PARAMETERS"
printf 'STAR_index_root\t%s\n' "$(realpath "$INDEX_ROOT")" >> "$PARAMETERS"
printf 'Libraries\t20\n' >> "$PARAMETERS"
printf 'STAR_mode\tper_library_two_pass_Basic\n' >> "$PARAMETERS"
printf 'Minimum_intron_length\t20\n' >> "$PARAMETERS"
printf 'Maximum_intron_length\t1000000\n' >> "$PARAMETERS"
printf 'Minimum_novel_junction_overhang\t8\n' >> "$PARAMETERS"
printf 'Minimum_annotated_junction_overhang\t1\n' >> "$PARAMETERS"
printf 'Maximum_mismatch_fraction\t0.04\n' >> "$PARAMETERS"
printf 'Maximum_multimapping_loci\t20\n' >> "$PARAMETERS"
printf 'Output_BAM\tcoordinate_sorted_by_samtools\n' >> "$PARAMETERS"
printf 'Gene_counts\tSTAR_ReadsPerGene\n' >> "$PARAMETERS"
printf 'Duplicate_read_removal\tfalse\n' >> "$PARAMETERS"
printf 'STAR_threads\t%s\n' "$THREADS" >> "$PARAMETERS"
printf 'Samtools_threads\t%s\n' "$SAMTOOLS_THREADS" >> "$PARAMETERS"
printf 'Samtools_memory_per_thread\t%s\n' "$SAMTOOLS_SORT_MEM" >> "$PARAMETERS"
printf 'Resume_mode\t%s\n' "$RESUME" >> "$PARAMETERS"
printf 'Open_file_soft_limit\t%s\n' "$(ulimit -Sn)" >> "$PARAMETERS"
printf 'STAR_version\t%s\n' "$(STAR --version 2>&1 | head -n 1)" >> "$PARAMETERS"
printf 'samtools_version\t%s\n' "$(samtools --version 2>&1 | head -n 1)" >> "$PARAMETERS"

# Rebuild the manifest atomically on every invocation. This avoids duplicate or
# truncated rows if a previous run stopped while appending to the manifest.
MAP_MANIFEST_TMP="${MAP_MANIFEST}.tmp.$$"
trap 'rm -f "$MAP_MANIFEST_TMP"' EXIT
printf 'Group\tSpecies_code\tSpecies_name\tReference_code\tStage\tBioProject\tBioSample\tLibrary\tClean_R1\tClean_R2\tSorted_BAM\tBAM_index\tSTAR_final_log\tSTAR_junctions\tSTAR_gene_counts\n' > "$MAP_MANIFEST_TMP"

mapfile -t RECORDS < <(python3 - "$CLEAN_MANIFEST" <<'PY'
import csv, os, re, sys
with open(sys.argv[1], encoding="utf-8-sig", newline="") as h:
    rows = list(csv.DictReader(h, delimiter="\t"))
cols = ["Group", "Species_code", "Species_name", "Reference_code", "Stage",
        "BioProject", "BioSample", "Library", "Clean_R1", "Clean_R2"]
missing = [x for x in cols if not rows or x not in rows[0]]
if missing:
    raise SystemExit("ERROR: missing clean-manifest columns: " + ", ".join(missing))
if len(rows) != 20:
    raise SystemExit(f"ERROR: expected 20 libraries; found {len(rows)}")
libs = [x["Library"].strip() for x in rows]
if len(set(libs)) != 20:
    raise SystemExit("ERROR: duplicate library IDs")
for x in rows:
    lib = x["Library"].strip()
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", lib):
        raise SystemExit(f"ERROR: unsafe library ID: {lib!r}")
    r1 = os.path.realpath(os.path.expanduser(x["Clean_R1"].strip()))
    r2 = os.path.realpath(os.path.expanduser(x["Clean_R2"].strip()))
    for p in (r1, r2):
        if not os.path.isfile(p) or os.path.getsize(p) == 0:
            raise SystemExit(f"ERROR: missing or empty clean FASTQ for {lib}: {p}")
    values = [x[k].strip() for k in cols[:8]] + [r1, r2]
    print("\x1f".join(values))
PY
)
[[ ${#RECORDS[@]} -eq 20 ]] || {
    echo "ERROR: expected 20 validated clean libraries; found ${#RECORDS[@]}" >&2
    exit 1
}

# Validate every required index before starting the first long alignment.
declare -A CHECKED_REFERENCES=()
for record in "${RECORDS[@]}"; do
    IFS=$'\x1f' read -r _group _species _species_name reference _stage _bioproject \
        _biosample _library _clean1 _clean2 <<< "$record"
    [[ -n "${CHECKED_REFERENCES[$reference]:-}" ]] && continue
    index_dir="$INDEX_ROOT/$reference"
    [[ -s "$index_dir/Genome" && -s "$index_dir/SA" && -s "$index_dir/SAindex" ]] || {
        echo "ERROR: incomplete STAR index: $index_dir" >&2
        exit 1
    }
    CHECKED_REFERENCES[$reference]=1
done
echo "Preflight PASS: ${#CHECKED_REFERENCES[@]} STAR reference indices"

N=0
for record in "${RECORDS[@]}"; do
    IFS=$'\x1f' read -r group species species_name reference stage bioproject biosample \
        library clean1 clean2 <<< "$record"
    index_dir="$INDEX_ROOT/$reference"
    [[ -s "$index_dir/Genome" && -s "$index_dir/SA" && -s "$index_dir/SAindex" ]] || {
        echo "ERROR: incomplete STAR index for $library: $index_dir" >&2
        exit 1
    }

    N=$((N + 1))
    sample_key="${group}_${species}_${stage}_${library}"
    sample_key=${sample_key//[^A-Za-z0-9_.-]/_}
    sample_out="$ALIGN_ROOT/$group/$species/$stage/$library"
    mkdir -p "$sample_out/samtools_tmp"
    prefix="$sample_out/${library}."
    unsorted_bam="${prefix}Aligned.out.bam"
    bam="${prefix}Aligned.sortedByCoord.out.bam"
    bai="$bam.bai"
    final_log="${prefix}Log.final.out"
    junctions="${prefix}SJ.out.tab"
    gene_counts="${prefix}ReadsPerGene.out.tab"

    # A completed library must have all key STAR products plus a valid,
    # coordinate-sorted BAM. A missing BAI can be regenerated without mapping.
    bam_valid=0
    if [[ -s "$bam" ]] && samtools quickcheck "$bam" >/dev/null 2>&1; then
        bam_valid=1
    fi
    if (( bam_valid == 1 )) && [[ ! -s "$bai" ]]; then
        echo "[$N/20] REINDEX: $library"
        samtools index -@ "$SAMTOOLS_THREADS" "$bam"
    fi
    if (( bam_valid == 1 )) && [[ -s "$bai" && -s "$final_log" && -s "$junctions" && -s "$gene_counts" ]]; then
        echo "[$N/20] SKIP completed: $group | $species->$reference | $stage | $library"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$group" "$species" "$species_name" "$reference" "$stage" "$bioproject" \
            "$biosample" "$library" "$(realpath "$clean1")" "$(realpath "$clean2")" \
            "$(realpath "$bam")" "$(realpath "$bai")" "$(realpath "$final_log")" \
            "$(realpath "$junctions")" "$(realpath "$gene_counts")" >> "$MAP_MANIFEST_TMP"
        continue
    fi

    if [[ "$RESUME" == "1" ]]; then
        echo "[$N/20] CLEAN incomplete outputs: $library"
        # Exact, library-scoped targets only. Completed libraries are untouched.
        rm -rf -- "${prefix}_STARtmp"
        rm -f -- "$unsorted_bam" "$bam" "$bai" \
            "${prefix}Log.out" "$final_log" "${prefix}Log.progress.out" \
            "$junctions" "$gene_counts" "$sample_out/${library}.STAR.stdout.log"
        find "$sample_out/samtools_tmp" -mindepth 1 -maxdepth 1 \
            -name "${library}*" -delete 2>/dev/null || true
    fi

    echo "[$N/20] STAR: $group | $species->$reference | $stage | $library"
    STAR \
        --runThreadN "$THREADS" \
        --genomeDir "$index_dir" \
        --readFilesIn "$clean1" "$clean2" \
        --readFilesCommand zcat \
        --twopassMode Basic \
        --outFilterType BySJout \
        --outFilterMultimapNmax 20 \
        --outFilterMismatchNoverReadLmax 0.04 \
        --alignSJoverhangMin 8 \
        --alignSJDBoverhangMin 1 \
        --alignIntronMin 20 \
        --alignIntronMax 1000000 \
        --alignMatesGapMax 1000000 \
        --outSAMtype BAM Unsorted \
        --outSAMattributes NH HI AS nM MD \
        --outSAMattrRGline "ID:$sample_key" "SM:$sample_key" "LB:$library" "PL:ILLUMINA" \
        --quantMode GeneCounts \
        --outFileNamePrefix "$prefix" \
        > "$sample_out/${library}.STAR.stdout.log" 2>&1

    [[ -s "$unsorted_bam" && -s "$final_log" && -s "$junctions" && -s "$gene_counts" ]] || {
        echo "ERROR: incomplete STAR output for $library" >&2
        exit 1
    }
    samtools sort \
        -@ "$SAMTOOLS_THREADS" \
        -m "$SAMTOOLS_SORT_MEM" \
        -T "$sample_out/samtools_tmp/${library}" \
        -o "$bam" "$unsorted_bam"
    samtools quickcheck -v "$bam"
    samtools index -@ "$SAMTOOLS_THREADS" "$bam"
    [[ -s "$bai" ]] || { echo "ERROR: BAM index missing for $library" >&2; exit 1; }
    rm -f "$unsorted_bam"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$group" "$species" "$species_name" "$reference" "$stage" "$bioproject" \
        "$biosample" "$library" "$(realpath "$clean1")" "$(realpath "$clean2")" \
        "$(realpath "$bam")" "$(realpath "$bai")" "$(realpath "$final_log")" \
        "$(realpath "$junctions")" "$(realpath "$gene_counts")" >> "$MAP_MANIFEST_TMP"
done

[[ "$N" -eq 20 ]] || { echo "ERROR: expected 20 alignments; completed $N" >&2; exit 1; }

mv -f -- "$MAP_MANIFEST_TMP" "$MAP_MANIFEST"
trap - EXIT

python3 "$SCRIPT_DIR/summarize_star_mapping_qc.py" \
    --manifest "$MAP_MANIFEST" \
    --output "$MAP_QC" \
    --run-qc "$RUN_QC"

echo "PASS: STAR two-pass alignment completed for all 20 clean libraries"
echo "Mapping manifest: $MAP_MANIFEST"
echo "Mapping QC: $MAP_QC"
echo "Run QC: $RUN_QC"
