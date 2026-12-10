# Phase 1 notes: 3REAP and DEXSeq examples in tests/

These are the examples as written (human, paired-end, CFIm25 project). Nothing in tests/ was modified.

## 1. Entry points and arguments

| File | How it is called | Arguments |
|---|---|---|
| `tests/3-REAP_workflow.sh` | `bash 3-REAP_workflow.sh` | None. You edit the USER CONFIGURATION block: `fastq_path`, `work_path`, `sample_file`, `threads_per_job`, `trim_threads`, `max_jobs`, `lap_dist` (24), `star_index_path`, `refPAS_file`, `chromsizes`. `PROJECT_DIR` is two levels above the script. |
| `tests/modules/trim_N-5T_fq.py` | Step 2, R2 only | `--rawfastq`, `--out_dir`, `--random_NT_len` (default 6; the workflow passes 0) |
| `tests/modules/genome_LAPandPAS_define.R` | Step 6, per sample | `-bedLAP <bed>`, `-out <prefix>`, `-refPAS <PAS.main.tsv>`, `-misM 2`, `-dist 24` |
| `tests/modules/combine_all_sample_PAS_count_tables.R` | Step 6, after all samples | `-csv <dir>`, `-out <csv>`, `--pattern <regex>` |
| `tests/modules/norm_bedgraph.pl` | Step 7 (bigWigs) | `-t <total reads>`, `-i <bedgraph>` |
| `tests/DEXseq.R` | `Rscript DEXseq.R` | None. You edit the config block: `BASE_DIR`, `COUNTS_CSV`, `SAMPLES_TXT`, `ANNO_FILE`, `DESIGN_FILE`, `ANNO_GTF`, `OUT_PARENT`, `AXES`, `PAS_TYPE_REGEX`, thresholds, `USE_RUV`/`RUV_K`/`RUV_BATCH_VAR`, `GENES_OF_INTEREST`, `USE_CACHE`. |

Workflow steps:
1. UMI extraction (disabled)
2. cutadapt trimming
3. repair.sh, then STAR
4. Deduplication (symlink placeholder)
5. BAM to BED (R2 only)
6. LAP/PAS assignment and count tables
7. bigWigs

## 2. Required tools and packages

- **Command-line tools:** cutadapt, BBMap `repair.sh`, STAR, samtools, bedtools (`bamtobed`, `genomeCoverageBed`), `bedGraphToBigWig`, perl. umi_tools appears only in commented-out code.
- **Python:** `trim_N-5T_fq.py` imports Biopython (`Bio.Seq`) but never uses it. Biopython is not installed locally.
- **R, LAP/combine modules:** tidyverse, plyranges, GenomicRanges, GenomicAlignments, dplyr, ggplot2, patchwork.
- **R, DEXseq.R (required):** DEXSeq, SummarizedExperiment, GenomicRanges, DESeq2, ggplot2, ggrepel, scales, limma, dplyr, tidyr, tibble, matrixStats, stringr. RUVSeq is needed because `USE_RUV <- TRUE`.
- **R, DEXseq.R (optional, figures only):** rtracklayer, ggtranscript, ggforce, patchwork.

## 3. Human-specific and hard-coded inputs

- **Paths in the workflow:** `fastq_path=/compbio/data/ClaireMoore/cmoore_021.CFIm25_OE/raw/` and `work_path=/compbio/data/ClaireMoore/cmoore_021.CFIm25_OE/processed/3_REAP`.
- **Path in DEXseq.R:** `BASE_DIR <- "/compbio/analysis/ClaireMoore/cmoore_021.CFIm25_OE"`.
- **Genome and index:** `${PROJECT_DIR}/data/ref/star_index_hg38` and `${PROJECT_DIR}/data/ref/hg38.chrom.sizes`.
- **PolyA_DB:** `${PROJECT_DIR}/data/PolyA_DB_v4.1/hg38.PAS.main.tsv` in the workflow, and `data/PolyA_DB_v4.1/hg38.PAS.main.tsv` in DEXseq.R.
- **Annotation:** `data/ref/hg38.refGene.gtf` (DEXseq.R `ANNO_GTF`). It is used only for genome-map figures and matched on the `gene_name` attribute.
- **Modules path:** `${PROJECT_DIR}/scripts/3-REAP/modules`, so the workflow expects to sit in `scripts/3-REAP/`.
- **Chromosome names:**
  - The LAP script hard-codes `"chrM"` in its `non-chrM` statistic. The dmel FlyBase name is `mitochondrion_genome`.
  - Nothing else assumes a "chr" prefix. PAS IDs are parsed from `chr:strand:pos`.
- **Sample manifest:** `data/sample.txt`, with three tab-separated columns (name, R1 path, R2 path). The design is paired-end throughout.
- **Sample-name parsing:** the LAP script takes the sample name as the BED basename before the first `.`, which is why `data/samples.tsv` uses underscores. It also splits read IDs on `_` into readID/UMI.
- **Adapters:** Illumina TruSeq R1 `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` and R2 `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`.
- **DEXseq.R inputs:**
  - `data/cluster.all.reads.csv`, `data/sample_name.txt`, `data/design.txt` (tab-separated, sample rownames).
  - `AXES` is set for condition (control/TGFB) × plasmid (control/CFIm25). `GENES_OF_INTEREST` keys match those axes.
  - `PAS_TYPE_REGEX <- "^3'UTR"` keeps only `3'UTR` sites. In `data/ref/dmel.PAS.main.tsv` this would drop the Intergenic (32,933), Intron (18,467), Downstream (1,396) and other classes. Sites between an upstream gene and a miRNA are likely in those classes. This is flagged only; nothing was changed.
  - Gene-ID columns tried, in order: `Gene Symbol`, `GeneSymbol`, `Ensembl ID`, `RefSeq Gene ID`, `FANTOM ID`. `dmel.PAS.main.tsv` has `GeneSymbol`, so that one matches.

## 4. Read processing in the example vs the GEO processing notes

| Step | 3REAP example | GEO notes for GSE85368 |
|---|---|---|
| Layout | Paired-end; R2 carries the polyA-site end | Single-end |
| Adapter clipping | R1: cutadapt `A{20}`/`G{20}` (`-O 20 -n 2`), then the TruSeq adapter (`--nextseq-trim=10`), then `A{18}`, then 5'-anchored adapter reads discarded. R2: cutadapt TruSeq R2 adapter, then 5'-anchored adapter reads discarded. Minimum length 20 (R1) or 18 (R2). | `fastx_clipper -a TGGAATT` |
| 5' trimming | R2 only, `trim_N-5T_fq.py --random_NT_len 0`. It removes a leading T-run of ≥8 T's (≤2 non-T mismatches allowed) and drops reads shorter than 18 nt. | First 4 nt removed |
| Aligner and mode | STAR, default end-to-end with soft-clipping allowed, `--outFilterType BySJout --outFilterMultimapNmax 1 --outFilterScoreMinOverLread 0.2 --outFilterMatchNminOverLread 0.2` | Bowtie2 local |
| MAPQ | No explicit filter. Uniqueness comes from `outFilterMultimapNmax 1`; the MAPQ column is carried along but not filtered. | MAPQ ≥ 10 |
| Dedup | Symlink placeholder (none) | Not stated |
| PASS / LAP rule | The LAP is the 3' end of the R2 alignment on the reversed strand: `end-1` if the reversed strand is +, `start` if it is −. It counts only if the soft clip at that end is ≤ `misM` (2) nt. No A-tail test. | PASS read = ≥2 non-genomic A's after alignment |

The example's rule *rejects* reads whose LAP end has more than 2 nt of soft clip. The GEO PASS rule *requires* at least 2 unaligned A's at the 3' end. The two rules point in opposite directions for reads that still carry A's.

## 5. The 3'-end position file before matching to PolyA_DB sites

- **Text file on disk:** `${work_path}/04_bed/<sample>.dedup_R2.sorted.bed`. It is R2 alignments only (`samtools view -f 128 -F 4`), passed through `bedtools bamtobed -cigar` and `sort -k1,1`.
  - Columns: `chr`, `start` (0-based), `end`, `readID`, `MAPQ`, `strand` (read strand), `CIGAR`. No header.
- **Where LAPs are first computed:** in `genome_LAPandPAS_define.R` from that BED, saved as `${work_path}/05_LAP_PAS/<sample>_LAP_bed.rds`.
  - It is an R data.frame with the BED columns plus `UMI`, `strand_rev`, `LAP` (0-based position), `CIGAR_head/tail_symbol/value` and `LAP_anno` (`LAP` or `NO`).
  - `<sample>_mapped_read.bed` is also written, but it holds alignment spans, not LAP points.

## 6. Matching PASS reads to sites, and the count format for DEXSeq

- **Reference sites:** the PolyA_DB table is read with `read.delim`. Coordinates come from `PAS_ID` (`chr:strand:pos`) when there are no `Chromosome`/`Position`/`Strand` columns, and each site becomes a 1-nt range.
- **Matching:** `GenomicRanges::distanceToNearest(LAP, PAS, ignore.strand = FALSE)`.
  - Each LAP gets its single nearest same-strand site.
  - A read is kept if `LAP_anno == "LAP"` and `distance < dist`. `dist = 24`. GenomicRanges `distance()` gives 0 for both the same and adjacent positions, so `< 24` keeps reads whose LAP is within about ±24 nt of the site, upstream or downstream.
  - Unmatched reads are dropped.
- **Per-sample output:** `<sample>_cluster.all.reads.csv`, with columns `hit_PAS_ID,<sample>` (reads per PAS_ID).
  - Also written: `<sample>_LAPs_24.PASS.rds`, `<sample>_stats.csv`, and the PASS BEDs (`_PASS_bw_LAP24.bed`, `_positon.bed`, `_PAS.bed`).
- **Merged count table:** `05_LAP_PAS/PAS_quant/cluster.all.reads.csv`, built by `combine_all_sample_PAS_count_tables.R` (outer merge on `hit_PAS_ID`, NA → 0).
  - Format: comma-separated, unquoted, header `hit_PAS_ID,<sample1>,<sample2>,...`, integer counts.
- **What DEXseq.R reads:**
  - That CSV, which must have a `hit_PAS_ID` column. Columns are picked by `sample_name.txt`, or all non-ID columns if `SAMPLES_TXT` is NULL.
  - IDs must match `PAS_ID` in the annotation file. `data/ref/dmel.PAS.main.tsv` already uses `chr:strand:pos` IDs (e.g. `2L:+:8632`).
  - `design.txt` rownames must equal the count-matrix column order.
- **The DEXSeq model:**
  - `groupID` = gene symbol, `featureID` = PAS_ID with `:` replaced by `_`.
  - Design: `~ sample + exon + <var>:exon`, plus `W_k:exon` when RUV is on.
  - PAS are kept if their summed "this" counts are ≥ 10; genes need at least 2 PAS.
