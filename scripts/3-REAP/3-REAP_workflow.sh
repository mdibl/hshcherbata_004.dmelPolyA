#!/usr/bin/env bash
### 3-REAP: Alternative Polyadenylation pipeline
### Fly (FlyBase r6.69) single-end 3'READS / 3'READS+ adaptation of tests/3-REAP_workflow.sh.
### Every change from the example is listed in output/phase2_changes.md.
###
### Usage (as in the example):
###   bash scripts/3-REAP/3-REAP_workflow.sh 2>&1 | tee pipeline_run_$(date +%Y%m%d_%H%M).log
### Optional: restrict the run to some samples by sample_id, e.g. a test run:
###   bash scripts/3-REAP/3-REAP_workflow.sh WT_Body_R3 2>&1 | tee ...

#####################################################
###  USER CONFIGURATION — EDIT THESE            ###
#####################################################

# Auto-detect project root (one directory above scripts/3-REAP/)
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# Pipeline outputs (FASTQ paths come from the sample sheet)
work_path=${PROJECT_DIR}/output/3reap    # all pipeline outputs go here

# Sample sheet: tab-separated, one header line, one sample per line
#   sample_id  run  tissue  genotype  protocol  read_length  fastq_path
sample_file=${PROJECT_DIR}/data/samples.tsv

# Parallelism
threads_per_job=8    # STAR alignment threads per sample
trim_threads=2       # cutadapt threads per invocation
max_jobs=4           # maximum samples processed in parallel

# Read structure (from output/check_reads/read_structure.txt)
adapter=TGGAATT          # 3' adapter (GEO: fastx_clipper -a TGGAATT)
prefix_len_3READS=4      # random 5' nt before the T-run, 3'READS
prefix_len_3READSplus=6  # random 5' nt before the T-run, 3'READS+

# PASS read definition (GEO / Liu et al. 2017)
min_nonA=2           # >= this many non-genomic A's at the LAP end
min_mapq=10          # MAPQ filter

# Reference files
lap_dist=24          # LAP-to-PAS assignment window (±nt); propagates to Step 6 and Step 7 track names
star_index_path=${PROJECT_DIR}/data/ref/star_index_dmel_r6.69   # built by scripts/3-REAP/build_star_index.sh
refPAS_file=${PROJECT_DIR}/data/ref/dmel.PAS.main.tsv
chromsizes=${star_index_path}/chrNameLength.txt

#####################################################
###  DERIVED PATHS — DO NOT EDIT               ###
#####################################################
modules_path=${PROJECT_DIR}/scripts/3-REAP/modules

# Sample rows to process: all samples, or only the sample_ids given as arguments
manifest() {
    tail -n +2 "${sample_file}" | tr -d '\r' | \
    awk -F'\t' -v ids="$*" 'BEGIN { n = split(ids, a, " "); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
                            n == 0 || ($1 in keep)'
}
selected_ids="$*"
for id in ${selected_ids}; do
    if ! manifest | cut -f1 | grep -qx "${id}"; then
        echo "ERROR: sample_id '${id}' not found in ${sample_file}" >&2
        exit 1
    fi
done
samples() { manifest ${selected_ids}; }

prefix_for() {
    case "$1" in
        3READS)     echo "${prefix_len_3READS}" ;;
        3READSplus) echo "${prefix_len_3READSplus}" ;;
        *)          echo "" ;;
    esac
}

echo "=== 3-REAP pipeline ==="
echo "    Project : ${PROJECT_DIR}"
echo "    Output  : ${work_path}"
echo "    Samples : ${sample_file} ($(samples | cut -f1 | tr '\n' ' '))"
echo "    PAS ref : ${refPAS_file}"
echo ""

# ─────────────────────────────────────────────────────────────────────────────
# Step 1. UMI extraction  (disabled — no UMIs in 3'READS / 3'READS+)
# ─────────────────────────────────────────────────────────────────────────────

# ─────────────────────────────────────────────────────────────────────────────
# Step 2. Adapter clipping and random 5' prefix removal  (single-end, parallel)
#   The single-end reads have the example's R2 layout (5' prefix, T-run, genomic),
#   so they follow the R2 branch and keep the R2 file names.
#   The T-run is kept: its non-genomic A's define PASS reads after alignment.
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 2] Adapter / 5' prefix trimming..."

job_count=0
while IFS=$'\t' read -r sample run tissue genotype protocol read_length fastq_1; do
    prefix_len=$(prefix_for "${protocol}")
    if [[ -z "${prefix_len}" ]]; then
        echo "  ERROR: unknown protocol '${protocol}' for ${sample}; skipping" >&2
        continue
    fi
    {
        outpath=${work_path}/01_trim/${sample}
        mkdir -p "${outpath}"

        # Raw read count (for scripts/summarize_3reap.py)
        if [[ ! -f "${outpath}/raw_read_count.txt" ]]; then
            zcat "${fastq_1}" | awk 'END { print NR / 4 }' > "${outpath}/raw_read_count.txt"
        fi

        outfile_r2=${outpath}/${sample}_R2_trimAdapt.5Ttrimmed.fastq.gz
        if [[ -f "${outfile_r2}" ]]; then
            echo "  [skip] ${sample}"
        else
            echo "  [trim] ${sample} (prefix ${prefix_len} nt)"
            r2_adapt=${outpath}/${sample}_R2_trimAdapt.fastq.gz
            cutadapt --quiet -j "${trim_threads}" -m 18 -O 3 --nextseq-trim=10 \
                -a "adapter=${adapter};min_overlap=3;max_error_rate=0.100000" \
                -o "${r2_adapt}" "${fastq_1}"
            python3 "${modules_path}/trim_N-5T_fq.py" \
                --rawfastq "${r2_adapt}" --out_dir "${outpath}" \
                --random_NT_len "${prefix_len}" --skip_T_trim
            rm -f "${r2_adapt}"
        fi
    } &
    ((job_count++))
    if ((job_count >= max_jobs)); then
        wait -n
        ((job_count--))
    fi
done < <(samples)
wait

# ─────────────────────────────────────────────────────────────────────────────
# Step 3. Align with STAR  (single-end; no pair repair needed)
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 3] STAR alignment..."

job_count=0
while IFS=$'\t' read -r sample run tissue genotype protocol read_length fastq_1; do
    {
        trim_dir=${work_path}/01_trim/${sample}
        star_dir=${work_path}/02_align/${sample}/star
        star_bam=${star_dir}/Aligned.sortedByCoord.out.bam

        if [[ -f "${star_bam}" ]]; then
            echo "  [skip] ${sample}: already aligned"
        else
            echo "  [align] ${sample}"
            mkdir -p "${star_dir}"

            STAR --runThreadN "${threads_per_job}" \
                --readFilesCommand zcat \
                --genomeDir "${star_index_path}" \
                --readFilesIn "${trim_dir}/${sample}_R2_trimAdapt.5Ttrimmed.fastq.gz" \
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
    } &
    ((job_count++))
    if ((job_count >= max_jobs)); then
        wait -n
        ((job_count--))
    fi
done < <(samples)
wait

echo "[Step 3] Compiling alignment statistics..."
stats_out=${work_path}/02_align/stats_STAR_summary.csv
echo "Sample,Total Reads,Uniquely Mapped (%),Multi-Loci (%),Unmapped:Mismatches (%),Unmapped:TooShort (%),Unmapped:Other (%)" > "${stats_out}"
for logfile in "${work_path}"/02_align/*/star/*Log.final.out; do
    sample=$(basename "$(dirname "$(dirname "${logfile}")")")
    total_reads=$(grep    "Number of input reads"                       "${logfile}" | awk '{print $NF}')
    uniquely_mapped=$(grep "Uniquely mapped reads %"                    "${logfile}" | awk '{print $NF}')
    multiple_mapped=$(grep "% of reads mapped to multiple loci"         "${logfile}" | awk '{print $NF}')
    unmapped_mm=$(grep     "% of reads unmapped: too many mismatches"   "${logfile}" | awk '{print $NF}')
    unmapped_short=$(grep  "% of reads unmapped: too short"             "${logfile}" | awk '{print $NF}')
    unmapped_other=$(grep  "% of reads unmapped: other"                 "${logfile}" | awk '{print $NF}')
    echo "${sample},${total_reads},${uniquely_mapped},${multiple_mapped},${unmapped_mm},${unmapped_short},${unmapped_other}" >> "${stats_out}"
done

# ─────────────────────────────────────────────────────────────────────────────
# Step 4. PCR deduplication  (symlink placeholder — swap ln for umi_tools dedup to enable)
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 4] Deduplication..."

job_count=0
while IFS=$'\t' read -r sample run tissue genotype protocol read_length fastq_1; do
    {
        star_bam=${work_path}/02_align/${sample}/star/Aligned.sortedByCoord.out.bam
        outpath=${work_path}/03_dedup/${sample}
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
    } &
    ((job_count++))
    if ((job_count >= max_jobs)); then
        wait -n
        ((job_count--))
    fi
done < <(samples)
wait

# ─────────────────────────────────────────────────────────────────────────────
# Step 5. BAM → BED  (mapped reads with MAPQ >= min_mapq)
#   columns 1-7: bedtools bamtobed -cigar (chr, start, end, readID, MAPQ, strand, CIGAR)
#   column 8   : nonA = non-genomic A's soft-clipped at the LAP end
#     reads are antisense to the RNA, so the LAP end is the read's 5' end:
#     + strand alignment -> T's at the right end of the leading soft clip
#     - strand alignment -> A's at the left end of the trailing soft clip (SEQ is rev-comp)
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 5] BAM → BED..."

bed_outdir=${work_path}/04_bed
mkdir -p "${bed_outdir}"

job_count=0
while IFS=$'\t' read -r sample run tissue genotype protocol read_length fastq_1; do
    {
        final_bed=${bed_outdir}/${sample}.dedup_R2.sorted.bed
        if [[ -f "${final_bed}" ]]; then
            echo "  [skip] ${sample}: BED exists"
        else
            echo "  [bed] ${sample}"
            tmp=${bed_outdir}/${sample}.tmp
            samtools view -F 4 -q "${min_mapq}" -b -o "${tmp}.bam" \
                "${work_path}/03_dedup/${sample}/${sample}.dedup.bam"
            bedtools bamtobed -cigar -i "${tmp}.bam" > "${tmp}.bed7"
            samtools view "${tmp}.bam" | awk -F'\t' -v OFS='\t' '{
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
            }' > "${tmp}.nonA"

            # Both streams come from the same BAM in the same order; check read IDs line by line
            if paste "${tmp}.bed7" "${tmp}.nonA" | awk -F'\t' -v OFS='\t' '
                    $4 != $8 { print "ERROR: read ID mismatch at line " NR ": " $4 " vs " $8 > "/dev/stderr"; exit 1 }
                    { print $1, $2, $3, $4, $5, $6, $7, $9 }' > "${tmp}.bed8"; then
                sort -k1,1 "${tmp}.bed8" > "${final_bed}"
            else
                echo "  ERROR: ${sample}: BED/nonA mismatch; no BED written" >&2
            fi
            rm -f "${tmp}.bam" "${tmp}.bed7" "${tmp}.nonA" "${tmp}.bed8"
        fi
    } &
    ((job_count++))
    if ((job_count >= max_jobs)); then
        wait -n
        ((job_count--))
    fi
done < <(samples)
wait

echo "  Read counts per sample:"
wc -l "${bed_outdir}"/*.sorted.bed | tee "${bed_outdir}/stats_deduped_reads.txt"

total_bed_reads=$(cat "${bed_outdir}"/*.sorted.bed 2>/dev/null | wc -l)
if [[ "${total_bed_reads:-0}" -eq 0 ]]; then
    echo "ERROR: All BED files are empty. Check trimming and alignment." >&2
    exit 1
fi

# ─────────────────────────────────────────────────────────────────────────────
# Step 6. Define LAPs (PASS reads) and assign to PAS  (FlyBase r6.69 catalog; parallel per sample)
# ─────────────────────────────────────────────────────────────────────────────
# -minA N  : PASS read = >= N non-genomic A's at the LAP end
# -dist N  : assign LAPs to PAS within ±N nt (set by lap_dist above)
echo "[Step 6] LAP/PAS analysis (minA=${min_nonA}, dist=${lap_dist} nt)..."

lap_dir=${work_path}/05_LAP_PAS
quant_dir=${lap_dir}/PAS_quant
mkdir -p "${lap_dir}" "${quant_dir}"

job_count=0
while IFS=$'\t' read -r sample run tissue genotype protocol read_length fastq_1; do
    {
        if [[ -f "${quant_dir}/${sample}_cluster.all.reads.csv" ]]; then
            echo "  [skip] ${sample}: LAP/PAS output exists"
        else
            echo "  [LAP] ${sample}"
            Rscript "${modules_path}/genome_LAPandPAS_define.R" \
                -bedLAP "${bed_outdir}/${sample}.dedup_R2.sorted.bed" \
                -out    "${lap_dir}/${sample}" \
                -refPAS "${refPAS_file}" \
                -minA "${min_nonA}" -dist "${lap_dist}" && \
            mv "${lap_dir}/${sample}_cluster.all.reads.csv" "${quant_dir}/"
        fi
    } &
    ((job_count++))
    if ((job_count >= max_jobs)); then
        wait -n
        ((job_count--))
    fi
done < <(samples)
wait

# Combine every per-sample table present (re-run each time so later samples are included)
Rscript "${modules_path}/combine_all_sample_PAS_count_tables.R" \
    -csv "${quant_dir}" -out "${quant_dir}/cluster.all.reads.csv" \
    --pattern "_cluster\\.all\\.reads\\.csv$"
Rscript "${modules_path}/combine_all_sample_PAS_count_tables.R" \
    -csv "${lap_dir}" -out "${quant_dir}/stats_PAS.csv" \
    --pattern ".*_stats\\.csv$"

# ─────────────────────────────────────────────────────────────────────────────
# Step 7. bigWig generation  (parallelized across sample × track type)
# ─────────────────────────────────────────────────────────────────────────────
echo "[Step 7] Generating bigWig tracks..."

job_count=0
for type in "PASS_bw_LAP${lap_dist}" "PASS_bw_LAP${lap_dist}_positon" "PASS_bw_LAP${lap_dist}_PAS" "mapped_read"; do
    bw_outdir=${work_path}/06_bigwig/${type}
    mkdir -p "${bw_outdir}"
    while IFS=$'\t' read -r sample run tissue genotype protocol read_length fastq_1; do
        {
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
        } &
        ((job_count++))
        if ((job_count >= max_jobs)); then
            wait -n
            ((job_count--))
        fi
    done < <(samples)
done
wait
chmod 775 "${work_path}"/06_bigwig/*/*.bw

echo ""
echo "=== 3-REAP pipeline complete! ==="
