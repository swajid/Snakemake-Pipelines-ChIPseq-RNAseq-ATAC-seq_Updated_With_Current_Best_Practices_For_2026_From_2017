# ATAC-seq Snakemake Workflow (2026)

This workflow is designed for **bulk paired-end ATAC-seq** and focuses on modern QC and downstream accessibility analysis. It deliberately treats ATAC-seq as more than “ChIP-seq with open chromatin peaks”: fragment structure, Tn5 offset handling, mitochondrial contamination, FRiP, and TSS enrichment are all handled explicitly.

## What it does

1. raw FASTQ QC with FastQC
2. adapter/quality trimming with fastp
3. post-trim FastQC
4. Bowtie2 alignment
5. BAM sorting, indexing, duplicate marking
6. filtered BAM generation with:
   - mapping-quality filtering
   - proper-pair requirement
   - duplicate exclusion
   - mitochondrial filtering
   - blacklist filtering
7. ATAC-specific QC:
   - samtools stats
   - deepTools fragment-size metrics
   - TSS enrichment profile + metric
   - FRiP
   - deepTools fingerprint plot
8. Tn5-shifted BAM for signal visualization
9. MACS3 paired-end peak calling
10. pooled replicate peak calling per condition
11. consensus peakset across all pooled conditions
12. featureCounts/SAF peak matrix
13. DESeq2 differential accessibility
14. browser-ready bigWig tracks
15. MultiQC aggregation

## Sample sheet

Edit `samples.tsv` before running.

Required columns:

- `sample`
- `condition`
- `replicate`
- `fastq_1`
- `fastq_2`

ATAC-seq in this repository assumes **paired-end** data. Do not leave `fastq_2` empty.

## Notes on method choices

### Alignment
Bowtie2 is used as a stable general-purpose short-read aligner for bulk ATAC-seq.

### Duplicate handling
Duplicates are marked and then excluded from the filtered BAM used for signal generation, peak calling, and accessibility counting.

### Mitochondrial reads
Mitochondrial reads are removed because they can dominate libraries and distort downstream accessibility metrics.

### Tn5 offset handling
Signal generation uses a Tn5-shifted BAM, while MACS3 peak calling is performed in paired-end mode from the filtered paired BAM.

### Peak calling
MACS3 in `BAMPE` mode is used for paired-end peak calling. This is a pragmatic and transparent default for bulk ATAC-seq.

### TSS enrichment
The workflow computes an aggregate TSS profile and a simple enrichment score from shifted signal. This gives an interpretable assay-specific QC output instead of relying on BAM statistics alone.

### Differential accessibility
A consensus peakset plus featureCounts and DESeq2 is used to generate inspectable accessibility matrices and pairwise differential results.

## Expected outputs

- `results/bam/*.filtered.bam`
- `results/bam_shifted/*.atacshift.bam`
- `results/signal/*.bw`
- `results/peaks/<sample>/<sample>.peaks.bed`
- `results/qc/tss_enrichment/*.metrics.tsv`
- `results/qc/frip/*.tsv`
- `results/consensus/all_conditions.consensus.bed`
- `results/counts/consensus_peaks.featureCounts.txt`
- `results/deseq2/*.tsv`
- `results/multiqc/multiqc_report.html`

## Run

```bash
cd atacseq
snakemake   --cores 16   --use-conda   --conda-frontend mamba   --rerun-incomplete   --printshellcmds   --show-failed-logs
```

## Configuration tips

- use the correct blacklist BED for your genome build
- provide a BED of transcription start sites in `reference.tss_bed`
- make sure `reference.chrom_sizes` matches the same reference build
- edit `contrasts.tsv` for the differential accessibility comparisons you want

## References

- Snakemake deployment and execution guidance
- ENCODE ATAC-seq standards and audit guidance
- deepTools alignmentSieve / bamCoverage / bamPEFragmentSize ecosystem
- MACS3 paired-end peak calling
- samtools / Picard / bedtools / featureCounts
