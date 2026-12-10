#!/usr/bin/env bash
### Download the FlyBase r6.69 genome FASTA and build the STAR index used by 3-REAP_workflow.sh.
### Usage: bash scripts/3-REAP/build_star_index.sh [threads]
###   FLYBASE_URL=<release fasta dir> overrides the download location.
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
threads=${1:-8}

ref_dir=${PROJECT_DIR}/data/ref
fasta_gz=${ref_dir}/dmel-all-chromosome-r6.69.fasta.gz
index_dir=${ref_dir}/star_index_dmel_r6.69
release_url=${FLYBASE_URL:-https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/dmel_r6.69_FB2026_03/fasta}

# 1. Download the genome FASTA (release FB2026_03, from the GFF header) and verify md5
# download to a temporary name so a failed transfer never leaves a file that looks complete
if [[ ! -s "${fasta_gz}" ]]; then
    wget -O "${fasta_gz}.part" "${release_url}/dmel-all-chromosome-r6.69.fasta.gz"
    mv "${fasta_gz}.part" "${fasta_gz}"
fi
wget -q -O "${ref_dir}/dmel-r6.69.fasta.md5sum.txt.part" "${release_url}/md5sum.txt"
mv "${ref_dir}/dmel-r6.69.fasta.md5sum.txt.part" "${ref_dir}/dmel-r6.69.fasta.md5sum.txt"
expected=$(awk '$2 ~ /dmel-all-chromosome-r6.69.fasta.gz$/ {print $1}' "${ref_dir}/dmel-r6.69.fasta.md5sum.txt")
actual=$(md5sum "${fasta_gz}" | awk '{print $1}')
if [[ -z "${expected}" || "${expected}" != "${actual}" ]]; then
    echo "ERROR: md5 check failed for ${fasta_gz} (expected '${expected}', got '${actual}')" >&2
    exit 1
fi
echo "md5 OK: ${fasta_gz}"

# 2. Build the STAR index
#    No splice annotation: FlyBase GFF exon Parent= lists several transcripts per exon,
#    which STAR's GTF reader would treat as one transcript ID. STAR finds junctions de novo.
#    --genomeSAindexNbases 12 = min(14, log2(144e6)/2 - 1)
#    --genomeChrBinNbits   16 = min(18, log2(144e6 / ~1870 sequences))
#    Chromosome names are the first word of each FASTA header (2L, 3R, X, mitochondrion_genome, ...).
if [[ -f "${index_dir}/SA" ]]; then
    echo "STAR index exists: ${index_dir}"
    exit 0
fi
mkdir -p "${index_dir}"
tmp_fa=${index_dir}/dmel-all-chromosome-r6.69.fasta
zcat "${fasta_gz}" > "${tmp_fa}"
STAR --runMode genomeGenerate \
    --runThreadN "${threads}" \
    --genomeDir "${index_dir}" \
    --genomeFastaFiles "${tmp_fa}" \
    --genomeSAindexNbases 12 \
    --genomeChrBinNbits 16 \
    --outFileNamePrefix "${index_dir}/"
rm -f "${tmp_fa}"

echo "STAR index built: ${index_dir}"
echo "chrom sizes: ${index_dir}/chrNameLength.txt"
