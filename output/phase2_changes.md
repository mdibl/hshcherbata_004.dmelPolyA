# Phase 2: 3REAP adapted for fly, with every change from tests/

The `tests/` files are unchanged. Copies are in `scripts/3-REAP/` so that the example's `PROJECT_DIR=../..` and `modules_path` logic works as written.

Basis for the read-processing changes (`output/check_reads/read_structure.txt`):
- **Layout:** both protocols have the 3REAP *R2* layout: random 5′ prefix, then T-run, then genomic sequence (antisense). The site is at the read's 5′ end, so the example's LAP position and strand flip apply unchanged.
- **Prefix:** 3'READS has a 4-nt prefix (position 5 is 87% T). 3'READS+ has a 6-nt prefix (positions 1–5 mixed, position 6 45% C, position 7 73% T).
- **T-runs:** mostly 2–7 nt after the prefix, below the example's hard-coded ≥8-nt T-trim.
- **Adapter:** TGGAATT (in 20% of 3'READS reads and 48% of 3'READS+ reads), not TruSeq.
- **Layout type:** single-end only.

PASS read definition (GEO / Liu et al. 2017, as you chose): MAPQ ≥10 and **≥2 non-genomic A's** at the LAP end after alignment. A PASS read is *assigned* if its LAP is within the example's 24-nt window of a catalog PAS.

## Files

| File | Origin |
|---|---|
| `scripts/3-REAP/3-REAP_workflow.sh` | from `tests/3-REAP_workflow.sh`, modified |
| `scripts/3-REAP/modules/trim_N-5T_fq.py` | from tests, modified |
| `scripts/3-REAP/modules/genome_LAPandPAS_define.R` | from tests, modified |
| `scripts/3-REAP/modules/combine_all_sample_PAS_count_tables.R` | from tests, byte-identical |
| `scripts/3-REAP/modules/norm_bedgraph.pl` | from tests, byte-identical |
| `scripts/3-REAP/build_star_index.sh` | new: genome download and STAR index |
| `scripts/summarize_3reap.py` | new: writes `output/3reap/run_summary.tsv` |

In the two modified modules (`trim_N-5T_fq.py`, `genome_LAPandPAS_define.R`), line endings changed from CRLF to LF.

## 3-REAP_workflow.sh

### Invocation and structure
1. **Arguments:** it now takes one argument: `<sample_id>` runs that sample, and `--combine` merges count tables. The example took no arguments.
2. **Sample lookup:** the sample row comes from `data/samples.tsv` (7 columns, header) instead of the 3-column `data/sample.txt` (name, R1, R2).
3. **Loops:** every `while read … done < sample_file` loop, the `{ … } &` background jobs and the `max_jobs`/`wait -n` throttling are replaced by a single in-line run of one sample. The skip-if-exists checks are kept.
4. **Error handling:** `set -euo pipefail` is added, so a failed step stops the run. If a step fails part-way, delete that step's partial output before rerunning, because the skip-if-exists checks would otherwise accept it.

### Config block
5. **Raw data path:** `fastq_path=/compbio/data/ClaireMoore/...` is removed; the FASTQ path comes from `samples.tsv`.
6. **Output path:** `work_path=/compbio/data/ClaireMoore/.../processed/3_REAP` becomes `${PROJECT_DIR}/output/3reap`. Per-sample outputs go in `output/3reap/<sample_id>/{01_trim,02_align,03_dedup,04_bed,05_LAP_PAS,06_bigwig}`.
7. **Removed setting:** `max_jobs` is removed.
8. **Index:** `star_index_path=data/ref/star_index_hg38` becomes `data/ref/star_index_dmel_r6.69`.
9. **PAS table:** `refPAS_file=data/PolyA_DB_v4.1/hg38.PAS.main.tsv` becomes `data/ref/dmel.PAS.main.tsv`.
10. **Chrom sizes:** `chromsizes=data/ref/hg38.chrom.sizes` becomes `${star_index_path}/chrNameLength.txt`, which STAR writes.
11. **New settings:**
    - `adapter=TGGAATT`
    - `prefix_len_3READS=4`, `prefix_len_3READSplus=6` (chosen per sample from the `protocol` column)
    - `min_nonA=2`
    - `min_mapq=10`
    - `lap_dist=24` is unchanged.

### Step 1 (UMI)
12. The commented-out umi_tools block is removed and replaced by a note: there are no UMIs in these libraries.

### Step 2 (trimming)
13. **Raw read count:** written to `01_trim/raw_read_count.txt` (`zcat | awk 'END{print NR/4}'`) for the summary.
14. **R1 branch removed:** single-end data has no R1, so the polyA/polyG, TruSeq R1 and `A{18}` passes and the 5′-anchored discard are gone.
15. **Adapter:** cutadapt `-a "rd2Adapter=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT;…"` becomes `-a "adapter=TGGAATT;min_overlap=3;max_error_rate=0.100000"`. `-m 18 -O 3 --nextseq-trim=10` are kept. The output is written with `-o` instead of a pipe.
16. **Second cutadapt pass dropped:** the R2 pass (`-g …;min_overlap=20 --discard-trimmed`) can never fire with a 7-nt adapter.
17. **Prefix trim:** `trim_N-5T_fq.py --random_NT_len 0` becomes `--random_NT_len ${prefix_len} --skip_T_trim`, which trims only the prefix and keeps the T-run. `python` becomes `python3`.
18. **File names:** `${sample}_R2_trimAdapt[.5Ttrimmed].fastq.gz` becomes `${sample}_trimAdapt[.5Ttrimmed].fastq.gz`.

### Step 3 (alignment)
19. **repair.sh removed:** there are no pairs to repair, and the step that deleted the repaired FASTQs goes with it.
20. **Single-end STAR:** `--readFilesIn R1 R2` becomes `--readFilesIn <trimmed FASTQ>`. **All other STAR parameters are unchanged.** STAR's default local end extension soft-clips the T-run.
21. **Stats:** the STAR stats CSV is written per sample to `output/3reap/<id>/02_align/stats_STAR_summary.csv` rather than looping over all samples.

### Step 4 (dedup)
22. Unchanged symlink placeholder, apart from the per-sample paths and the removed umi_tools comment.

### Step 5 (BAM to BED)
23. **Filter:** `samtools view -f 128 -F 4` becomes `samtools view -F 4 -q 10`. Single-end reads have no flag 128, and MAPQ ≥10 comes from GEO. With STAR unique-only, every kept read has MAPQ 255.
24. **nonA column:** `bedtools bamtobed -cigar` is kept, and an 8th column `nonA` is added. It counts the non-genomic A's at the LAP end with plain POSIX awk:
    - forward alignment: the T's at the right end of the leading soft clip
    - reverse alignment: the A's at the left end of the trailing soft clip
    - Both streams come from the same filtered BAM, and read IDs are checked line by line before the `paste`.
25. **File name:** `<sample>.dedup_R2.sorted.bed` becomes `output/3reap/<id>/04_bed/<id>.dedup.sorted.bed`.
26. **Empty-output check:** the empty-BED error check now applies to the one sample instead of all samples.

### Step 6 (LAP/PAS)
27. **PASS argument:** the R module is called with `-minA ${min_nonA}` instead of `-misM 2`.
28. **Outputs:** they stay in `output/3reap/<id>/05_LAP_PAS/`. `<id>_cluster.all.reads.csv` and `<id>_stats.csv` are *copied* to `output/3reap/PAS_quant/` instead of `mv`.
29. **Combining:** the two `combine_all_sample_PAS_count_tables.R` calls now run only under `--combine`. Their patterns are unchanged, and they write `output/3reap/PAS_quant/{cluster.all.reads.csv,stats_PAS.csv}`.

### Step 7 (bigWig)
30. **Per sample:** the four track types run in a plain loop over one sample, written to `output/3reap/<id>/06_bigwig/<type>/`. The commands are unchanged.

## modules/trim_N-5T_fq.py
31. **Biopython import removed:** `from Bio.Seq import Seq` was imported but never used. Keeping it would make Biopython a dependency.
32. **New flag:** `--skip_T_trim` (`fastq_trim_Ts(..., skip_T_trim=False)`) skips the T-run trim. Without the flag, behaviour is unchanged.

## modules/genome_LAPandPAS_define.R
33. **Argument:** `-misM` (default 2) becomes `-minA` (default 2).
34. **BED columns:** the BED is read with 8 columns; `nonA` is added.
35. **PASS rule:** `LAP_anno` was `"NO"` when the LAP-end soft clip was >2 nt. It is now `"LAP"` only when `nonA >= minA`.
36. **Plots:** `geom_vline(xintercept=misM)` becomes `minA` in the two existing soft-clip plots.
37. **Mitochondrion:** `mapped_chr != "chrM"` becomes `"mitochondrion_genome"`. The stat label `non-chrM` is kept.

Everything else in the module is unchanged: LAP position, strand flip, `distanceToNearest`, `distance < dist`, output files and PDFs.

## build_star_index.sh (new)
- Downloads `dmel-all-chromosome-r6.69.fasta.gz` and `md5sum.txt` from `https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/dmel_r6.69_FB2026_03/fasta/` into `data/ref/`, then checks the md5. The file goes to a `.part` name first and is renamed only on success. `FLYBASE_URL` overrides the location.
  - The release FB2026_03 comes from the GFF header.
  - `https://ftp.flybase.net` fails the TLS handshake from `ada`; `s3ftp.flybase.org` was confirmed reachable (HTTP 200 on `md5sum.txt`).
- Builds `data/ref/star_index_dmel_r6.69` with `STAR --runMode genomeGenerate --genomeSAindexNbases 12 --genomeChrBinNbits 16`.
  - There is **no splice annotation**: FlyBase GFF exon `Parent=` lists several transcripts, which STAR's GTF reader would misread. STAR finds junctions de novo.
  - Chromosome names are the first word of each FASTA header (`2L`, `X`, `mitochondrion_genome`, …), which match the PAS table.

## summarize_3reap.py (new)
- **Sources:** `01_trim/raw_read_count.txt` and `05_LAP_PAS/<id>_stats.csv` for each sample in `data/samples.tsv`.
- **Output:** `output/3reap/run_summary.tsv` with these columns:
  - `total_reads` = raw reads
  - `mapped_mapq10` = BED rows
  - `pass_reads` = stats `LAP_reads`
  - `pass_assigned` = stats `LAP_f24`
  - `pass_unassigned` = pass_reads − pass_assigned
  - `liu_tableS1_pass_reads` = Table S1 value
- Samples not yet run get `NA`.

## Flags (not acted on)
- **STAR thresholds:** `--outFilterScoreMinOverLread/MatchNminOverLread 0.2` were set for read pairs. On ~40–70-nt single reads that is only about 8–14 nt. Unique-only mapping (`outFilterMultimapNmax 1`) still guards against spurious hits.
- **Coordinate convention:** the R module treats catalog `Position` as 0-based (from PolyA_DB). If the FlyBase-derived positions are 1-based, matches are off by 1 nt. That is well inside the 24-nt window, so assigned counts are unaffected in practice.
- **plyranges:** the R module loads plyranges but never uses it. If it is missing on /compbio, its `install.packages` call will fail, because plyranges is a Bioconductor package.
- **Large files:** the FASTA, STAR index, BAMs and BEDs are written under `data/ref/` and `output/3reap/`.

## Commands on /compbio, in order
```
cd /compbio/analysis/HalynaShcherbata/hshcherbata_004.dmelPolyA
conda activate reap-env      # provides STAR, cutadapt, samtools, bedtools, UCSC tools, R packages
command -v STAR cutadapt samtools bedtools genomeCoverageBed bedGraphToBigWig Rscript python3 wget
Rscript -e 'for (p in c("tidyverse","plyranges","GenomicRanges","GenomicAlignments","patchwork")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'

bash scripts/3-REAP/build_star_index.sh 8

bash scripts/3-REAP/3-REAP_workflow.sh WT_Body_R3
python3 scripts/summarize_3reap.py          # check WT_Body_R3 against 8.6M before continuing

for s in $(tail -n +2 data/samples.tsv | cut -f1 | grep -vx WT_Body_R3); do
    bash scripts/3-REAP/3-REAP_workflow.sh "$s" || break
done
bash scripts/3-REAP/3-REAP_workflow.sh --combine
python3 scripts/summarize_3reap.py
```
