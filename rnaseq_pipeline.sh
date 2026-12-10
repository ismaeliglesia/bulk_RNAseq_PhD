#!/usr/bin/env bash
# =============================================================================
# Bulk RNA-seq pipeline: QC, trimming, two-pass STAR alignment, gene counts
# Author : Ismael de la Iglesia San Sebastián (TFM, MUBBC, UAM)
#
# Stages (choose with --stages, e.g. "1-8", "3,4,5", "6-8"):
#   1. Download Ensembl genome + GTF (same release) and build the STAR index
#   2. Merge sequencing lanes per sample (any number of lanes)
#   3. Pre-trimming QC            (FastQC + MultiQC)
#   4. Adapter / quality trimming (Trim Galore)
#   5. Post-trimming QC           (FastQC + MultiQC)
#   6. STAR pass 1: discover novel splice junctions in all samples, build a
#      junction-aware index
#   7. STAR pass 2: final sorted BAMs, per-gene counts and chimeric reads
#   8. Gene x sample count matrix (chosen strandedness) + strandedness check
#      + MultiQC report of the alignments
#
# Requirements: STAR >= 2.7, FastQC, MultiQC, Trim Galore (cutadapt),
#               samtools (optional, BAM indexing), curl or wget (stage 1)
# See README.md and environment.yml.
# =============================================================================

set -euo pipefail
ORIG_ARGS="$*"

# ---------------------------------------------------------------------------
# Defaults (all can be changed from the command line)
# ---------------------------------------------------------------------------
FASTQ_DIR="."
OUTDIR="./RESULTS"
INDEX_DIR="./star_index/hg38"
STAGES="2-8"
NTHREADS=16
ENSEMBL_RELEASE=108
STRANDEDNESS="reverse"     # unstranded | forward | reverse (dUTP / TruSeq stranded = reverse)
SJDB_OVERHANG=100          # read length - 1
SA_NBASES=14               # genomeSAindexNbases; ~min(14, log2(genome_length)/2 - 1) for small genomes
LOCAL_FASTA=""
LOCAL_GTF=""
MIN_READ_LENGTH=15

usage() {
    sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'
    cat <<EOF

Usage: bash $(basename "$0") [options]

  -i, --fastq-dir DIR       folder with raw FASTQs named <sample>_..._L00N_R{1,2}_001.fastq.gz
                            (lane part optional)                               [${FASTQ_DIR}]
  -o, --outdir DIR          results folder                                     [${OUTDIR}]
  -x, --index-dir DIR       STAR index folder (created by stage 1)             [${INDEX_DIR}]
  -s, --stages LIST         stages to run, e.g. 1-8 or 3,4,6-8                 [${STAGES}]
  -t, --threads N           threads                                            [${NTHREADS}]
  -r, --ensembl-release N   Ensembl release for genome AND annotation          [${ENSEMBL_RELEASE}]
      --strandedness S      unstranded | forward | reverse                     [${STRANDEDNESS}]
      --sjdb-overhang N     read length - 1                                    [${SJDB_OVERHANG}]
      --sa-nbases N         STAR genomeSAindexNbases (lower for small genomes) [${SA_NBASES}]
      --fasta FILE          use a local genome FASTA in stage 1 (no download)
      --gtf FILE            use a local GTF in stage 1 (no download)
  -h, --help                show this help
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--fastq-dir)       FASTQ_DIR="$2"; shift 2 ;;
        -o|--outdir)          OUTDIR="$2"; shift 2 ;;
        -x|--index-dir)       INDEX_DIR="$2"; shift 2 ;;
        -s|--stages)          STAGES="$2"; shift 2 ;;
        -t|--threads)         NTHREADS="$2"; shift 2 ;;
        -r|--ensembl-release) ENSEMBL_RELEASE="$2"; shift 2 ;;
        --strandedness)       STRANDEDNESS="$2"; shift 2 ;;
        --sjdb-overhang)      SJDB_OVERHANG="$2"; shift 2 ;;
        --sa-nbases)          SA_NBASES="$2"; shift 2 ;;
        --fasta)              LOCAL_FASTA="$2"; shift 2 ;;
        --gtf)                LOCAL_GTF="$2"; shift 2 ;;
        -h|--help)            usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
    esac
done

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
GENOME_DIR="${INDEX_DIR}/genome"
ANNOTATION_DIR="${INDEX_DIR}/annotation"
MERGED_DIR="${OUTDIR}/merged_fastq"
FASTQC_PRE_DIR="${OUTDIR}/fastqc-pre"
TRIMMED_DIR="${OUTDIR}/trimmed"
FASTQC_POST_DIR="${OUTDIR}/fastqc-post"
STAR_FIRST_DIR="${OUTDIR}/STAR_pass1"
SJ_INDEX_DIR="${STAR_FIRST_DIR}/SJ_index"
STAR_FINAL_DIR="${OUTDIR}/STAR_final"
COUNTS_DIR="${OUTDIR}/counts"
SAMPLES_FILE="${OUTDIR}/samples.txt"

ENSEMBL_BASE="https://ftp.ensembl.org/pub/release-${ENSEMBL_RELEASE}"
ENSEMBL_FASTA="${ENSEMBL_BASE}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
ENSEMBL_GTF="${ENSEMBL_BASE}/gtf/homo_sapiens/Homo_sapiens.GRCh38.${ENSEMBL_RELEASE}.gtf.gz"

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
log()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
die()  { log "ERROR: $*" >&2; exit 1; }
require_tool() { command -v "$1" &>/dev/null || die "Required tool not found: $1"; }

# Expand "1-3,6" -> "1 2 3 6"
expand_stages() {
    local out=() part
    IFS=',' read -ra parts <<< "$1"
    for part in "${parts[@]}"; do
        if [[ "$part" =~ ^([0-9]+)-([0-9]+)$ ]]; then
            out+=($(seq "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}"))
        elif [[ "$part" =~ ^[0-9]+$ ]]; then
            out+=("$part")
        else
            die "Bad --stages value: $1"
        fi
    done
    echo "${out[@]}"
}

gtf_file()   { ls "${ANNOTATION_DIR}"/*.gtf 2>/dev/null | head -1; }
fasta_file() { ls "${GENOME_DIR}"/*.fa "${GENOME_DIR}"/*.fasta 2>/dev/null | head -1; }

# Sample IDs from raw FASTQ names: strip [_L00N]_R1[_001].fastq.gz
discover_samples() {
    shopt -s nullglob
    local f s
    local r1=("${FASTQ_DIR}"/*_R1*.fastq.gz)
    (( ${#r1[@]} > 0 )) || die "No *_R1*.fastq.gz files in ${FASTQ_DIR}"
    for f in "${r1[@]}"; do
        s=$(basename "$f")
        s=$(sed -E 's/(_L[0-9]{3})?_R1(_[0-9]{3})?\.fastq\.gz$//' <<< "$s")
        echo "$s"
    done | sort -u
}

read_samples() {
    [[ -s "${SAMPLES_FILE}" ]] || die "${SAMPLES_FILE} not found: run stage 2 first"
    mapfile -t SAMPLES < "${SAMPLES_FILE}"
}

# ---------------------------------------------------------------------------
# Stage 1 — Reference + STAR index
# ---------------------------------------------------------------------------
fetch() { if command -v curl &>/dev/null; then curl -fsSL -o "$2" "$1"; else wget -q -O "$2" "$1"; fi; }

stage1_build_index() {
    log "Stage 1: reference and STAR index (Ensembl release ${ENSEMBL_RELEASE})"
    mkdir -p "${GENOME_DIR}" "${ANNOTATION_DIR}"

    if [[ -n "${LOCAL_FASTA}" ]]; then
        cp "${LOCAL_FASTA}" "${GENOME_DIR}/genome.fa"
    else
        log "  Downloading genome FASTA"
        fetch "${ENSEMBL_FASTA}" "${GENOME_DIR}/genome.fa.gz"
        gunzip -f "${GENOME_DIR}/genome.fa.gz"
    fi
    if [[ -n "${LOCAL_GTF}" ]]; then
        cp "${LOCAL_GTF}" "${ANNOTATION_DIR}/annotation.gtf"
    else
        log "  Downloading GTF"
        fetch "${ENSEMBL_GTF}" "${ANNOTATION_DIR}/annotation.gtf.gz"
        gunzip -f "${ANNOTATION_DIR}/annotation.gtf.gz"
    fi
    {
        echo "ensembl_release=${ENSEMBL_RELEASE}"
        echo "fasta=${LOCAL_FASTA:-${ENSEMBL_FASTA}}"
        echo "gtf=${LOCAL_GTF:-${ENSEMBL_GTF}}"
        echo "date=$(date -I)"
    } > "${INDEX_DIR}/reference_info.txt"

    STAR --runMode genomeGenerate \
         --genomeDir "${INDEX_DIR}" \
         --genomeFastaFiles "$(fasta_file)" \
         --sjdbGTFfile "$(gtf_file)" \
         --sjdbOverhang "${SJDB_OVERHANG}" \
         --genomeSAindexNbases "${SA_NBASES}" \
         --runThreadN "${NTHREADS}" \
         --outFileNamePrefix "${INDEX_DIR}/"
    log "Stage 1 complete"
}

# ---------------------------------------------------------------------------
# Stage 2 — Merge lanes (originals are never modified)
# ---------------------------------------------------------------------------
stage2_merge_lanes() {
    log "Stage 2: merging lanes"
    mkdir -p "${MERGED_DIR}"
    discover_samples > "${SAMPLES_FILE}"
    read_samples
    local s r files
    for s in "${SAMPLES[@]}"; do
        for r in R1 R2; do
            mapfile -t files < <(ls "${FASTQ_DIR}/${s}"_L[0-9][0-9][0-9]_"${r}"*.fastq.gz \
                                    "${FASTQ_DIR}/${s}_${r}"*.fastq.gz 2>/dev/null | sort -u)
            (( ${#files[@]} > 0 )) || die "No ${r} files for sample ${s}"
            log "  ${s} ${r}: ${#files[@]} file(s)"
            cat "${files[@]}" > "${MERGED_DIR}/${s}_${r}.fastq.gz"
        done
    done
    log "Stage 2 complete: ${#SAMPLES[@]} samples listed in ${SAMPLES_FILE}"
}

# ---------------------------------------------------------------------------
# Stages 3 and 5 — FastQC + MultiQC
# ---------------------------------------------------------------------------
run_fastqc() {
    local indir="$1" outdir="$2" title="$3"
    mkdir -p "${outdir}"
    fastqc "${indir}"/*.fastq.gz -t "${NTHREADS}" -q -o "${outdir}"
    multiqc -q -f "${outdir}" -o "${outdir}" --title "${title}"
}
stage3_fastqc_pre()  { log "Stage 3: pre-trimming QC";  run_fastqc "${MERGED_DIR}"  "${FASTQC_PRE_DIR}"  "RNA-seq QC (pre-trimming)";  log "Stage 3 complete"; }
stage5_fastqc_post() { log "Stage 5: post-trimming QC"; run_fastqc "${TRIMMED_DIR}" "${FASTQC_POST_DIR}" "RNA-seq QC (post-trimming)"; log "Stage 5 complete"; }

# ---------------------------------------------------------------------------
# Stage 4 — Trim Galore
# ---------------------------------------------------------------------------
stage4_trim() {
    log "Stage 4: trimming"
    mkdir -p "${TRIMMED_DIR}"
    read_samples
    local s cores=$(( NTHREADS > 4 ? 4 : NTHREADS ))   # Trim Galore gains little above 4 cores
    for s in "${SAMPLES[@]}"; do
        log "  ${s}"
        trim_galore --paired --cores "${cores}" --length "${MIN_READ_LENGTH}" \
                    -o "${TRIMMED_DIR}" \
                    "${MERGED_DIR}/${s}_R1.fastq.gz" "${MERGED_DIR}/${s}_R2.fastq.gz" > /dev/null
        mv "${TRIMMED_DIR}/${s}_R1_val_1.fq.gz" "${TRIMMED_DIR}/${s}_R1.fastq.gz"
        mv "${TRIMMED_DIR}/${s}_R2_val_2.fq.gz" "${TRIMMED_DIR}/${s}_R2.fastq.gz"
    done
    log "Stage 4 complete"
}

# ---------------------------------------------------------------------------
# Stage 6 — STAR pass 1 and junction-aware index
# ---------------------------------------------------------------------------
stage6_star_first_pass() {
    log "Stage 6: STAR pass 1 (junction discovery)"
    mkdir -p "${STAR_FIRST_DIR}"
    read_samples
    local s
    for s in "${SAMPLES[@]}"; do
        log "  ${s}"
        STAR --runThreadN "${NTHREADS}" \
             --genomeDir "${INDEX_DIR}" \
             --readFilesIn "${TRIMMED_DIR}/${s}_R1.fastq.gz" "${TRIMMED_DIR}/${s}_R2.fastq.gz" \
             --readFilesCommand zcat \
             --outSAMtype None \
             --limitOutSJcollapsed 5000000 \
             --outFileNamePrefix "${STAR_FIRST_DIR}/${s}_" > /dev/null
    done

    # Keep novel (col6 = 0), canonical-motif (col5 > 0) junctions supported by > 2
    # uniquely mapped reads (col7), outside the mitochondrial genome
    cat "${STAR_FIRST_DIR}"/*_SJ.out.tab \
        | awk '($5 > 0 && $7 > 2 && $6 == 0 && $1 != "MT" && $1 != "chrM")' \
        | cut -f1-4 | sort -u > "${STAR_FIRST_DIR}/SJ_novel_filtered.tab"
    log "  Novel junctions retained: $(wc -l < "${STAR_FIRST_DIR}/SJ_novel_filtered.tab")"

    mkdir -p "${SJ_INDEX_DIR}"
    STAR --runMode genomeGenerate \
         --genomeDir "${SJ_INDEX_DIR}" \
         --genomeFastaFiles "$(fasta_file)" \
         --sjdbGTFfile "$(gtf_file)" \
         --sjdbFileChrStartEnd "${STAR_FIRST_DIR}/SJ_novel_filtered.tab" \
         --sjdbOverhang "${SJDB_OVERHANG}" \
         --genomeSAindexNbases "${SA_NBASES}" \
         --runThreadN "${NTHREADS}" \
         --outFileNamePrefix "${SJ_INDEX_DIR}/" > /dev/null
    log "Stage 6 complete"
}

# ---------------------------------------------------------------------------
# Stage 7 — STAR pass 2: BAM + GeneCounts + chimeric reads
# ---------------------------------------------------------------------------
stage7_star_final() {
    log "Stage 7: STAR pass 2 (final alignment)"
    mkdir -p "${STAR_FINAL_DIR}"
    read_samples
    local s
    for s in "${SAMPLES[@]}"; do
        log "  ${s}"
        STAR --runThreadN "${NTHREADS}" \
             --genomeDir "${SJ_INDEX_DIR}" \
             --readFilesIn "${TRIMMED_DIR}/${s}_R1.fastq.gz" "${TRIMMED_DIR}/${s}_R2.fastq.gz" \
             --readFilesCommand zcat \
             --outSAMtype BAM SortedByCoordinate \
             --outSAMattributes NH HI AS nM XS \
             --quantMode GeneCounts \
             \
             --chimSegmentMin 12 \
             --chimJunctionOverhangMin 8 \
             --chimOutJunctionFormat 1 \
             --chimMultimapScoreRange 3 \
             --chimScoreJunctionNonGTAG -4 \
             --chimMultimapNmax 20 \
             --chimNonchimScoreDropMin 10 \
             --chimMainSegmentMultNmax 1 \
             \
             --alignMatesGapMax 1000000 \
             --alignIntronMax 1000000 \
             --alignSJDBoverhangMin 10 \
             --alignEndsProtrude 20 ConcordantPair \
             --alignSJstitchMismatchNmax 5 -1 5 5 \
             --alignSplicedMateMapLminOverLmate 0 \
             --alignSplicedMateMapLmin 30 \
             \
             --peOverlapNbasesMin 12 \
             --peOverlapMMp 0.1 \
             \
             --outFilterMultimapNmax 20 \
             --outFilterMismatchNmax 100 \
             --outFilterScoreMinOverLread 0.25 \
             --outFilterMatchNminOverLread 0.25 \
             --limitOutSJcollapsed 50000000 \
             \
             --outFileNamePrefix "${STAR_FINAL_DIR}/${s}_" > /dev/null
        if command -v samtools &>/dev/null; then
            samtools index -@ "${NTHREADS}" "${STAR_FINAL_DIR}/${s}_Aligned.sortedByCoord.out.bam"
        fi
        log "  ${s}: $(grep 'Uniquely mapped reads %' "${STAR_FINAL_DIR}/${s}_Log.final.out" | cut -f2) uniquely mapped"
    done
    log "Stage 7 complete"
}

# ---------------------------------------------------------------------------
# Stage 8 — Count matrix, strandedness check, alignment report
# ---------------------------------------------------------------------------
stage8_count_matrix() {
    log "Stage 8: count matrix (${STRANDEDNESS})"
    mkdir -p "${COUNTS_DIR}"
    read_samples
    local col s
    case "${STRANDEDNESS}" in
        unstranded) col=2 ;;
        forward)    col=3 ;;
        reverse)    col=4 ;;
        *) die "--strandedness must be unstranded, forward or reverse" ;;
    esac

    # ReadsPerGene.out.tab: 4 summary lines (N_unmapped, N_multimapping, ...) then genes
    local matrix="${COUNTS_DIR}/counts_${STRANDEDNESS}.tsv"
    tail -n +5 "${STAR_FINAL_DIR}/${SAMPLES[0]}_ReadsPerGene.out.tab" | cut -f1 > "${matrix}.tmp"
    for s in "${SAMPLES[@]}"; do
        tail -n +5 "${STAR_FINAL_DIR}/${s}_ReadsPerGene.out.tab" | cut -f"${col}" \
            | paste "${matrix}.tmp" - > "${matrix}.tmp2"
        mv "${matrix}.tmp2" "${matrix}.tmp"
    done
    { printf "gene_id"; printf "\t%s" "${SAMPLES[@]}"; printf "\n"; cat "${matrix}.tmp"; } > "${matrix}"
    rm "${matrix}.tmp"

    # Strandedness check: reads counted on genes under each library type
    {
        printf "sample\tunstranded\tforward\treverse\tlikely\n"
        for s in "${SAMPLES[@]}"; do
            tail -n +5 "${STAR_FINAL_DIR}/${s}_ReadsPerGene.out.tab" | awk -v s="$s" '
                { u += $2; f += $3; r += $4 }
                END {
                    likely = (r > 3 * f) ? "reverse" : (f > 3 * r) ? "forward" : "unstranded"
                    printf "%s\t%d\t%d\t%d\t%s\n", s, u, f, r, likely
                }'
        done
    } > "${COUNTS_DIR}/strandedness_check.tsv"
    if awk -v want="${STRANDEDNESS}" 'NR > 1 && $5 != want { bad = 1 } END { exit !bad }' \
           "${COUNTS_DIR}/strandedness_check.tsv"; then
        log "  WARNING: --strandedness ${STRANDEDNESS} disagrees with the data; see ${COUNTS_DIR}/strandedness_check.tsv"
    fi

    multiqc -q -f "${STAR_FINAL_DIR}" "${FASTQC_POST_DIR}" -o "${OUTDIR}/multiqc" \
            --title "RNA-seq alignment report" 2>/dev/null || log "  (MultiQC report skipped)"
    log "Stage 8 complete: ${matrix}"
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
main() {
    mkdir -p "${OUTDIR}"
    local stages stage
    stages=$(expand_stages "${STAGES}")
    log "Running stages: ${stages}"

    for stage in ${stages}; do
        case "${stage}" in
            1|6|7) require_tool STAR ;;
            3|5)   require_tool fastqc; require_tool multiqc ;;
            4)     require_tool trim_galore; require_tool cutadapt ;;
        esac
    done

    # Record exactly how this run was launched and which tool versions were used
    {
        echo "command: $0 ${ORIG_ARGS}"
        echo "date: $(date -Iseconds)"
        for t in STAR fastqc multiqc trim_galore cutadapt samtools; do
            command -v "$t" &>/dev/null && echo "$t: $("$t" --version 2>&1 | head -1)"
        done
    } > "${OUTDIR}/run_info.txt"

    for stage in ${stages}; do
        case "${stage}" in
            1) stage1_build_index ;;
            2) stage2_merge_lanes ;;
            3) stage3_fastqc_pre ;;
            4) stage4_trim ;;
            5) stage5_fastqc_post ;;
            6) stage6_star_first_pass ;;
            7) stage7_star_final ;;
            8) stage8_count_matrix ;;
            *) die "Unknown stage ${stage}" ;;
        esac
    done
    log "Pipeline finished"
}

main "$@"
