# RNA-seq Snakemake Workflow (2026)

This workflow is designed for bulk short-read RNA-seq and deliberately exposes **two complementary analysis paths**:

1. **Salmon selective-alignment quantification** for transcript- and gene-level expression estimation
2. **STAR genomic alignment** for BAM-centric QC, splice-aware inspection, browser tracks, and count-based downstream analysis

That split reflects current practice: a modern RNA-seq workflow often needs both transcript-aware quantification and genomic alignments for QC and interpretation.

## What it does

1. raw FASTQ QC with FastQC
2. adapter/quality trimming with fastp
3. post-trim FastQC
4. decoy-aware gentrome construction
5. Salmon index build
6. Salmon quantification
7. STAR genome index build
8. STAR alignment
9. samtools stats
10. RSeQC metrics:
    - infer_experiment
    - read_distribution
    - geneBody_coverage
    - junction_annotation
    - junction_saturation
    - tin
11. featureCounts gene counts from STAR BAMs
12. tximport transcript and gene matrices from Salmon outputs
13. DESeq2 differential expression from Salmon+tximport
14. browser-ready bigWig tracks from STAR BAMs
15. MultiQC aggregation

## Sample sheet

Edit `samples.tsv` before running.

Required columns:

- `sample`
- `condition`
- `replicate`
- `fastq_1`
- `fastq_2` (leave blank for single-end if applicable)

Optional but useful:

- `batch`

## Notes on method choices

### Salmon
Salmon is used in selective-alignment mode against a decoy-aware gentrome, which is a strong default for modern expression quantification workflows.

### STAR
STAR is retained because genomic alignments are still valuable for inspection, splice-aware QC, browser tracks, junction interpretation, and tools that require coordinate-sorted BAMs.

### featureCounts
featureCounts provides a transparent gene-level count matrix from genomic alignments. This is useful even when Salmon is the main differential-expression route.

### RSeQC
RNA-seq quality control should not stop at mapping rates. Strandness, gene body coverage, read distribution, junction behavior, and TIN all matter.

### Differential expression
The workflow uses Salmon outputs summarized with tximport into DESeq2, which is a common and well-supported pattern for bulk RNA-seq.

## Expected outputs

- `results/salmon/<sample>/quant.sf`
- `results/star/<sample>/<sample>.Aligned.sortedByCoord.out.bam`
- `results/signal/<sample>.bw`
- `results/tximport/gene_counts.tsv`
- `results/tximport/transcript_counts.tsv`
- `results/featurecounts/gene_counts.txt`
- `results/deseq2/*.tsv`
- `results/multiqc/multiqc_report.html`

## Run

```bash
cd rnaseq
snakemake   --cores 16   --use-conda   --conda-frontend mamba   --rerun-incomplete   --printshellcmds   --show-failed-logs
```

## Configuration tips

- set `reference.salmon_transcript_fasta`, `reference.genome_fasta`, `reference.gtf`, and `reference.tx2gene`
- set `reference.rseqc_bed` to a BED12-style gene model compatible with RSeQC
- adjust `featurecounts.strandedness` and `star.extra` to match your library preparation
- edit `contrasts.tsv` for the pairwise comparisons you want

## References

- Snakemake deployment and best practices
- Salmon documentation for selective alignment and decoy-aware indexing
- STAR documentation
- featureCounts / Subread documentation
- RSeQC documentation
- MultiQC, samtools, deepTools
