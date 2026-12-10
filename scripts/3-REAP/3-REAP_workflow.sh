#!/usr/bin/env bash
### 3-REAP: Alternative Polyadenylation pipeline
### Fly (FlyBase r6.69) single-end 3'READS / 3'READS+ adaptation of tests/3-REAP_workflow.sh.
### Every change from the example is listed in output/phase2_changes.md.
###
### Usage:
###   bash scripts/3-REAP/3-REAP_workflow.sh <sample_id>   # one sample from data/samples.tsv
###   bash scripts/3-REAP/3-REAP_workflow.sh --combine     # merge per-sample PAS count tables
set -euo pipefail

#####################################################
###  USER CONFIGURATION — EDIT THESE            ###
#####################################################

# Auto-detect project root (one directory above scripts/3-REAP/)
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# Pipeline outputs: one subdirectory per sample, plus PAS_quant/ for combined tables
work_path=${PROJECT_DIR}/output/3reap

# Sample sheet: tab-separated with header
#   sample_id  run  tissue  genotype  protocol  read_length  fastq_path
sample_file=${PROJECT_DIR}/data/samples.tsv

# Threads
threads_per_job=8    # STAR alignment threads
trim_threads=2       # cutadapt threads

# Read structure (from output/check_reads/read_structure.txt)
adapter=TGGAATT      # 3' adapter (GEO: fastx_clipper -a TGGAATT)
prefix_len_3READS=4      # random 5' nt before the T-run, 3'READS
prefix_len_3READSplus=6  # random 5' nt before the T-run, 3'READS+

# PASS read / LAP-to-PAS assignment
min_nonA=2           # PASS read: >= this many non-genomic A's at the LAP end (GEO / Liu et al. 2017)
min_mapq=10          # MAPQ filter (GEO)
lap_dist=24          # LAP-to-PAS assignment window (±nt); propagates to Step 6 and Step 7 track names

# Reference files
star_index_path=${PROJECT_DIR}/data/ref/star_index_dmel_r6.69   # built by scripts/3-REAP/build_star_index.sh
refPAS_file=${PROJECT_DIR}/data/ref/dmel.PAS.main.tsv
chromsizes=${star_index_path}/chrNameLength.txt

#####################################################
###  DERIVED PATHS — DO NOT EDIT               ###
#####################################################
modules_path=${PROJECT_DIR}/scripts/3-REAP/modules
quant_dir=${work_path}/PAS_quant

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 <sample_id> | --combine" >&2
    exit 1
fi

# ─────────────────────────────────────────────────────────────────────────────
# Combine mode: merge per-sample PAS count tables (run after all samples)
# ─────────────────────────────────────────────────────────────────────────────
if [[ "$1" == "--combine" ]]; then
    echo "=== 3-REAP: combining PAS count tables in ${quant_dir} ==="
    Rscript "${modules_path}/combine_all_sample_PAS_count_tables.R" \
        -csv "${quant_dir}" -out "${quant_dir}/cluster.all.reads.csv" \
        --pattern "_cluster\\.all\\.reads\\.csv$"
    Rscript "${modules_path}/combine_all_sample_PAS_count_tables.R" \
        -csv "${quant_dir}" -out "${quant_dir}/stats_PAS.csv" \
        --pattern ".*_stats\\.csv$"
    echo "=== done ==="
    exit 0
fi

# ─────────────────────────────────────────────────────────────────────────────
# Single-sample mode: look up the sample in data/samples.tsv
# ─────────────────────────────────────────────────────────────────────────────
row=$(awk -F'\t' -v s="$1" 'NR > 1 && $1 == s' "${sample_file}")
if [[ -z "${row}" ]]; then
    echo "ERROR: sample_id '$1' not found in ${sample_file}" >&2
    exit 1
fi
IFS=$'\t' read -r sample run tissue genotype protocol read_length fastq_1 <<< "${row}"
fastq_1="${fastq_1%$'\r'}"

case "${protocol}" in
    3READS)     prefix_len=${prefix_len_3READS} ;;
    3READSplus) prefix_len=${prefix_len_3READSplus} ;;
    *) echo "ERROR: unknown protocol '${protocol}' for ${sample}" >&2; exit 1 ;;
esac

sample_dir=${work_path}/${sample}

echo "=== 3-REAP pipeline ==="
echo "    Project  : ${PROJECT_DIR}"
echo "    Sample   : ${sample} (${run}, ${protocol}, ${read_length} nt, prefix ${prefix_len} nt)"
echo "    FASTQ    : ${fastq_1}"
echo "    Output   : ${sample_dir}"
echo "    PAS table: ${refPAS_file}"
echo ""

# ─────────────────────────────────────────────────────────────────────────────
# Step 1. UMI extraction  (disabled — no UMIs in 3'READS / 3'READS+)
# ─────────────────────────────────────────────────────────────────────────────

# ─────────────────────────────────────────────────────────────────────────────
# Step 2. Adapter clipping and random 5' prefix removal (single-end)
#         The T-run is kept: its non-genomic A's define PASS reads after alignment.
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 2] Adapter / 5' prefix trimming..."

outpath=${sample_dir}/01_trim
outfile=${outpath}/${sample}_trimAdapt.5Ttrimmed.fastq.gz
mkdir -p "${outpath}"

if [[ ! -f "${outpath}/raw_read_count.txt" ]]; then
    zcat "${fastq_1}" | awk 'END { print NR / 4 }' > "${outpath}/raw_read_count.txt"
fi

if [[ -f "${outfile}" ]]; then
    echo "  [skip] ${sample}: trimmed FASTQ exists"
else
    echo "  [trim] ${sample}"
    r_adapt=${outpath}/${sample}_trimAdapt.fastq.gz
    cutadapt --quiet -j "${trim_threads}" -m 18 -O 3 --nextseq-trim=10 \
        -a "adapter=${adapter};min_overlap=3;max_error_rate=0.100000" \
        -o "${r_adapt}" "${fastq_1}"
    python3 "${modules_path}/trim_N-5T_fq.py" \
        --rawfastq "${r_adapt}" --out_dir "${outpath}" \
        --random_NT_len "${prefix_len}" --skip_T_trim
    rm -f "${r_adapt}"
fi

# ─────────────────────────────────────────────────────────────────────────────
# Step 3. Align with STAR (single-end)
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 3] STAR alignment..."

star_dir=${sample_dir}/02_align/star
star_bam=${star_dir}/Aligned.sortedByCoord.out.bam

if [[ -f "${star_bam}" ]]; then
    echo "  [skip] ${sample}: already aligned"
else
    echo "  [align] ${sample}"
    mkdir -p "${star_dir}"

    STAR --runThreadN "${threads_per_job}" \
        --readFilesCommand zcat \
        --genomeDir "${star_index_path}" \
        --readFilesIn "${outfile}" \
        --outReadsUnmapped None \
        --outFilterType BySJout \
        --limitBAMsortRAM 4000000000 \
        --outSAMattributes NH HI NM MD \
        --outSAMtype BAM SortedByCoordinate \
        --outFileNamePrefix "${star_dir}/" \
        --outFilterMultimapNmax 1 \
        --outFilterScoreMinOverLread 0.2 \
        --outFilterMatchNminOverLread 0.2
fi

echo "[Step 3] Compiling alignment statistics..."
stats_out=${sample_dir}/02_align/stats_STAR_summary.csv
logfile=${star_dir}/Log.final.out
echo "Sample,Total Reads,Uniquely Mapped (%),Multi-Loci (%),Unmapped:Mismatches (%),Unmapped:TooShort (%),Unmapped:Other (%)" > "${stats_out}"
total_reads=$(grep    "Number of input reads"                       "${logfile}" | awk '{print $NF}')
uniquely_mapped=$(grep "Uniquely mapped reads %"                    "${logfile}" | awk '{print $NF}')
multiple_mapped=$(grep "% of reads mapped to multiple loci"         "${logfile}" | awk '{print $NF}')
unmapped_mm=$(grep     "% of reads unmapped: too many mismatches"   "${logfile}" | awk '{print $NF}')
unmapped_short=$(grep  "% of reads unmapped: too short"             "${logfile}" | awk '{print $NF}')
unmapped_other=$(grep  "% of reads unmapped: other"                 "${logfile}" | awk '{print $NF}')
echo "${sample},${total_reads},${uniquely_mapped},${multiple_mapped},${unmapped_mm},${unmapped_short},${unmapped_other}" >> "${stats_out}"

# ─────────────────────────────────────────────────────────────────────────────
# Step 4. PCR deduplication  (symlink placeholder — swap ln for umi_tools dedup to enable)
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 4] Deduplication..."

outpath=${sample_dir}/03_dedup
bam_out=${outpath}/${sample}.dedup.bam
mkdir -p "${outpath}"

if [[ ! -f "${star_bam}.bai" ]] || [[ "${star_bam}" -nt "${star_bam}.bai" ]]; then
    samtools index "${star_bam}"
fi

if [[ -e "${bam_out}" ]]; then
    echo "  [skip] ${sample}: dedup link exists"
else
    ln -s "${star_bam}" "${bam_out}"
fi

# ─────────────────────────────────────────────────────────────────────────────
# Step 5. BAM → BED  (mapped reads with MAPQ >= min_mapq)
#   columns 1-7: bedtools bamtobed -cigar (chr, start, end, readID, MAPQ, strand, CIGAR)
#   column 8   : nonA = non-genomic A's soft-clipped at the LAP end
#     reads are antisense to the RNA, so the LAP end is the read's 5' end:
#     + strand alignment -> T's at the right end of the leading soft clip
#     - strand alignment -> A's at the left end of the trailing soft clip (SEQ is rev-comp)
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 5] BAM → BED..."

bed_outdir=${sample_dir}/04_bed
final_bed=${bed_outdir}/${sample}.dedup.sorted.bed
mkdir -p "${bed_outdir}"

if [[ -f "${final_bed}" ]]; then
    echo "  [skip] ${sample}: BED exists"
else
    echo "  [bed] ${sample}"
    filt_bam=${bed_outdir}/${sample}.mapq${min_mapq}.tmp.bam
    bed7=${bed_outdir}/${sample}.bed7.tmp
    nona=${bed_outdir}/${sample}.nonA.tmp

    samtools view -F 4 -q "${min_mapq}" -b -o "${filt_bam}" \
        "${work_path}/${sample}/03_dedup/${sample}.dedup.bam"
    bedtools bamtobed -cigar -i "${filt_bam}" > "${bed7}"
    samtools view "${filt_bam}" | awk -F'\t' -v OFS='\t' '{
        flag = $2; cig = $6; seq = $10; n = 0
        if (int(flag / 16) % 2 == 1) {
            if (match(cig, /[0-9]+S$/)) {
                s = substr(cig, RSTART, RLENGTH - 1) + 0; L = length(seq)
                while (n < s && substr(seq, L - s + 1 + n, 1) == "A") n++
            }
        } else {
            if (match(cig, /^[0-9]+S/)) {
                s = substr(cig, 1, RLENGTH - 1) + 0
                while (n < s && substr(seq, s - n, 1) == "T") n++
            }
        }
        print $1, n
    }' > "${nona}"

    # Both streams come from the same BAM in the same order; check read IDs line by line
    paste "${bed7}" "${nona}" | awk -F'\t' -v OFS='\t' '
        $4 != $8 { print "ERROR: read ID mismatch at line " NR ": " $4 " vs " $8 > "/dev/stderr"; exit 1 }
        { print $1, $2, $3, $4, $5, $6, $7, $9 }' | \
    sort -k1,1 > "${final_bed}"
    rm -f "${filt_bam}" "${bed7}" "${nona}"
fi

echo "  Read count: $(wc -l < "${final_bed}") ${final_bed}"
if [[ ! -s "${final_bed}" ]]; then
    echo "ERROR: BED file is empty — check trimming and alignment for ${sample}." >&2
    exit 1
fi

# ─────────────────────────────────────────────────────────────────────────────
# Step 6. Define LAPs (PASS reads) and assign to PAS  (FlyBase r6.69 PAS catalog)
# ─────────────────────────────────────────────────────────────────────────────
# -minA N  : PASS read = >= N non-genomic A's at the LAP end
# -dist N  : assign LAPs to PAS within ±N nt (set by lap_dist above)
echo "[Step 6] LAP/PAS analysis (minA=${min_nonA}, dist=${lap_dist} nt)..."

lap_dir=${sample_dir}/05_LAP_PAS
mkdir -p "${lap_dir}" "${quant_dir}"

if [[ -f "${lap_dir}/${sample}_cluster.all.reads.csv" ]]; then
    echo "  [skip] ${sample}: LAP/PAS output exists"
else
    echo "  [LAP] ${sample}"
    Rscript "${modules_path}/genome_LAPandPAS_define.R" \
        -bedLAP "${final_bed}" \
        -out    "${lap_dir}/${sample}" \
        -refPAS "${refPAS_file}" \
        -minA "${min_nonA}" -dist "${lap_dist}"
fi
cp "${lap_dir}/${sample}_cluster.all.reads.csv" "${lap_dir}/${sample}_stats.csv" "${quant_dir}/"

# ─────────────────────────────────────────────────────────────────────────────
# Step 7. bigWig generation
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 7] Generating bigWig tracks..."

for type in "PASS_bw_LAP${lap_dist}" "PASS_bw_LAP${lap_dist}_positon" "PASS_bw_LAP${lap_dist}_PAS" "mapped_read"; do
    bw_outdir=${sample_dir}/06_bigwig/${type}
    mkdir -p "${bw_outdir}"
    echo "  [bw] ${type} / ${sample}"
    input_bed=${lap_dir}/${sample}_${type}.bed
    total_reads=$(wc -l < "${input_bed}")

    # Sort to a temp file; genomeCoverageBed requires sorted BED and is called twice
    sorted_bed=$(mktemp)
    sort -k1,1 "${input_bed}" > "${sorted_bed}"

    genomeCoverageBed -bg -split -i "${sorted_bed}" -strand '+' -g "${chromsizes}" \
        > "${bw_outdir}/${sample}.plus.bedgraph"
    genomeCoverageBed -bg -split -i "${sorted_bed}" -strand '-' -g "${chromsizes}" \
        > "${bw_outdir}/${sample}.minus.bedgraph"
    rm -f "${sorted_bed}"

    "${modules_path}/norm_bedgraph.pl" -t "${total_reads}" -i "${bw_outdir}/${sample}.plus.bedgraph"
    "${modules_path}/norm_bedgraph.pl" -t "${total_reads}" -i "${bw_outdir}/${sample}.minus.bedgraph"

    # Give the minus strand negative values for IGV display
    awk -v FS="\t" -v OFS="\t" 'NR>1 {print $1,$2,$3,-$4}' \
        "${bw_outdir}/${sample}.minus.bedgraph.normalized" \
        > "${bw_outdir}/${sample}.minus.bedgraph.normalized1"

    bedGraphToBigWig "${bw_outdir}/${sample}.plus.bedgraph.normalized"   "${chromsizes}" \
        "${bw_outdir}/plus.${sample}.${type}.bw"
    bedGraphToBigWig "${bw_outdir}/${sample}.minus.bedgraph.normalized"  "${chromsizes}" \
        "${bw_outdir}/minus.${sample}.${type}.bw"
    bedGraphToBigWig "${bw_outdir}/${sample}.minus.bedgraph.normalized1" "${chromsizes}" \
        "${bw_outdir}/mi.${sample}.${type}.bw"

    rm -f "${bw_outdir}/${sample}".{plus,minus}.bedgraph \
          "${bw_outdir}/${sample}".{plus,minus}.bedgraph.normalized \
          "${bw_outdir}/${sample}.minus.bedgraph.normalized1"
done
chmod 775 "${sample_dir}"/06_bigwig/*/*.bw

echo ""
echo "=== 3-REAP pipeline complete for ${sample}! ==="
