#!/usr/bin/env bash
### Rerun only 3-REAP Step 6 (LAP definition and PAS assignment/counting) against the merged
### catalog, reusing the Step 5 BEDs in output/3reap/04_bed (no trimming or re-alignment).
### Same code and settings as Step 6 of scripts/3-REAP/3-REAP_workflow.sh; only refPAS_file and
### the output directory differ.
###
### Usage:
###   bash scripts/3-REAP/assign_merged.sh 2>&1 | tee assign_merged_$(date +%Y%m%d_%H%M).log

#####################################################
###  USER CONFIGURATION — EDIT THESE            ###
#####################################################
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

bed_outdir=${PROJECT_DIR}/output/3reap/04_bed          # Step 5 BEDs from the original run
work_path=${PROJECT_DIR}/output/3reap_merged           # outputs of this rerun
sample_file=${PROJECT_DIR}/data/samples.tsv
refPAS_file=${PROJECT_DIR}/data/ref/dmel.PAS.main.merged.tsv

max_jobs=4           # maximum samples processed in parallel
min_nonA=2           # PASS read: >= this many non-genomic A's at the LAP end
lap_dist=24          # LAP-to-PAS assignment window (±nt)

#####################################################
###  DERIVED PATHS — DO NOT EDIT               ###
#####################################################
modules_path=${PROJECT_DIR}/scripts/3-REAP/modules
lap_dir=${work_path}/05_LAP_PAS
quant_dir=${lap_dir}/PAS_quant
mkdir -p "${lap_dir}" "${quant_dir}"

if [[ ! -f "${refPAS_file}" ]]; then
    echo "ERROR: ${refPAS_file} not found" >&2
    exit 1
fi

echo "=== 3-REAP Step 6 rerun (merged catalog) ==="
echo "    BEDs    : ${bed_outdir}"
echo "    PAS ref : ${refPAS_file}"
echo "    Output  : ${work_path}"
echo ""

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
done < <(tail -n +2 "${sample_file}" | tr -d '\r')
wait

Rscript "${modules_path}/combine_all_sample_PAS_count_tables.R" \
    -csv "${quant_dir}" -out "${quant_dir}/cluster.all.reads.csv" \
    --pattern "_cluster\\.all\\.reads\\.csv$"
Rscript "${modules_path}/combine_all_sample_PAS_count_tables.R" \
    -csv "${lap_dir}" -out "${quant_dir}/stats_PAS.csv" \
    --pattern ".*_stats\\.csv$"

echo ""
echo "=== Step 6 rerun complete ==="
