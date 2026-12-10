# Bulk RNA-seq pipeline: two-pass STAR with novel-junction discovery

[![test](https://github.com/ismaeliglesia/bulk_RNAseq_PhD/actions/workflows/test.yml/badge.svg)](https://github.com/ismaeliglesia/bulk_RNAseq_PhD/actions/workflows/test.yml)

A bash pipeline for paired-end bulk RNA-seq, from raw FASTQs to a gene × sample count matrix. It
was written for my master's thesis (TFM, MUBBC, UAM) and used during my PhD. Its distinctive step is a
**cohort-level two-pass STAR alignment**: novel splice junctions found in *any* sample are pooled,
filtered and inserted into the index before the final alignment. Junctions supported in only a few
samples are therefore aligned consistently across the whole cohort. The final pass also reports
**chimeric reads** (STAR-Fusion-compatible settings), for downstream fusion detection.

```
raw FASTQs ─► 2 merge lanes ─► 3 FastQC ─► 4 Trim Galore ─► 5 FastQC ─► 6 STAR pass 1 ─► 7 STAR pass 2 ─► 8 count matrix
(any lanes)                                                              novel junctions    BAM + .bai        + strandedness
                                         1 Ensembl genome + GTF          from all samples   GeneCounts        check + MultiQC
                                           (same release) + index        → new index        chimeric reads
```

## Stages

| # | Stage | Output |
|---|---|---|
| 1 | Download the Ensembl GRCh38 genome **and** GTF of the same release (or use local files) and build the STAR index | `star_index/hg38/` + `reference_info.txt` |
| 2 | Find samples from Illumina file names and merge any number of lanes (raw files are never modified) | `merged_fastq/`, `samples.txt` |
| 3 | FastQC + MultiQC before trimming | `fastqc-pre/` |
| 4 | Adapter and quality trimming with Trim Galore (min. length 15) | `trimmed/` |
| 5 | FastQC + MultiQC after trimming | `fastqc-post/` |
| 6 | STAR pass 1 on every sample. Keeps junctions that are novel, have a canonical motif, are supported by > 2 unique reads and are not mitochondrial. Builds a junction-aware index | `STAR_pass1/SJ_novel_filtered.tab`, `STAR_pass1/SJ_index/` |
| 7 | STAR pass 2: coordinate-sorted, indexed BAMs, `ReadsPerGene`, chimeric junctions | `STAR_final/` |
| 8 | Gene × sample count matrix for the chosen library type, a strandedness check that warns if that choice disagrees with the data, and a MultiQC alignment report | `counts/`, `multiqc/` |

## Installation

```bash
conda env create -f environment.yml && conda activate rnaseq
```

or install STAR ≥ 2.7, FastQC, Trim Galore + Cutadapt, MultiQC and (optionally) samtools.

## Usage

FASTQs named like Illumina output, `<sample>_S1_L001_R1_001.fastq.gz` (the lane part is optional):

```bash
# once: reference + index (~32 GB RAM for the human genome)
bash rnaseq_pipeline.sh --stages 1 --threads 16 --ensembl-release 108

# everything else
bash rnaseq_pipeline.sh --fastq-dir raw/ --outdir RESULTS --stages 2-8 --threads 16 \
                        --strandedness reverse --sjdb-overhang 149   # 2x150 reads
```

Run `bash rnaseq_pipeline.sh --help` for all options. Any subset of stages can be rerun, e.g.
`--stages 6-8` after changing the junction filter. Each run writes the command and tool versions to
`RESULTS/run_info.txt`.

**Strandedness:** most stranded kits (TruSeq stranded, dUTP) are `reverse`. If unsure, run stage 8
and read `counts/strandedness_check.tsv`: it reports the reads assigned to genes under each library
type for every sample and the most likely one.

The count matrix is ready for DESeq2 / edgeR:

```r
counts <- read.delim("RESULTS/counts/counts_reverse.tsv", row.names = 1)
dds <- DESeq2::DESeqDataSetFromMatrix(counts, colData = coldata, design = ~ condition)
```

## Testing

`tests/run_test.sh` builds a tiny synthetic genome (4 genes, one on the minus strand) and
reverse-stranded paired-end reads for 2 samples × 2 lanes. About 10 % of the reads contain adapter
read-through, and one gene carries an unannotated exon-skipping isoform. The test runs all 8 stages
and checks that:

- the novel junction is discovered;
- the strandedness is detected as reverse;
- the counts reproduce the simulated expression differences.

It runs on every push via GitHub Actions.

```bash
bash tests/run_test.sh
```

## Changes from the 2023 version

- Genome and annotation now come from the **same Ensembl release**. Previously the FASTA was from
  release 108 and the GTF from release 106.
- Stages are chosen on the command line (`--stages 6-8`) instead of by commenting code.
- Lane merging handles any number of lanes and no longer deletes the raw FASTQs.
- Samples are tracked in `samples.txt` instead of path parsing with `cut -d/`, which broke with other
  folder depths.
- Stage 7 no longer depends on temporary files written by stage 6.
- Trimmed files are renamed with `mv`. The previous `rename` call used Perl syntax, which the
  util-linux `rename` listed in the requirements does not understand.
- The junction-aware index is written to the results folder, not the shared reference folder.
- Added: count matrix, strandedness check, BAM indexing, MultiQC alignment report, run log,
  conda environment, end-to-end test and CI.
