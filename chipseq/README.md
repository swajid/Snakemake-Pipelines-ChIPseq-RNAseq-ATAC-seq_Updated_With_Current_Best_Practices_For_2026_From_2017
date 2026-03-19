# ChIP-seq Snakemake Workflow (2026)

This workflow is designed for bulk ChIP-seq with support for **narrow-peak** transcription factor datasets and **broad-peak** chromatin mark datasets. It is most appropriate for short-read Illumina data and assumes the user provides a reference genome, a Bowtie2 index, a blacklist BED, and sample metadata with explicit biological conditions.

## What it does

1. raw FASTQ QC with FastQC
2. adapter/quality trimming with fastp
3. post-trim FastQC
4. Bowtie2 alignment
5. BAM sorting, indexing, duplicate marking
6. filtered BAM generation using mapping-quality and blacklist filters
7. ChIP-specific QC:
   - samtools flagstat / idxstats / stats
   - preseq library complexity extrapolation
   - phantompeakqualtools cross-correlation metrics
   - deepTools fingerprint plot
8. MACS3 peak calling:
   - narrow mode for TF-like datasets
   - broad mode for histone-like datasets
9. pooled replicate peak calling per condition
10. optional IDR for narrow-peak conditions with at least two replicates
11. consensus peakset across all pooled conditions
12. featureCounts quantification over consensus peaks
13. DESeq2 differential binding from the consensus matrix
14. browser-ready bigWig tracks
15. MultiQC aggregation

## Sample sheet

Edit `samples.tsv` before running.

Required columns:

- `sample`
- `condition`
- `replicate`
- `fastq_1`
- `fastq_2` (leave blank for single-end)
- `control` (sample name of matched input control, optional)
- `peak_mode` (`narrow` or `broad`)

Important assumptions:

- if `control` is populated, it must reference another row in `samples.tsv`
- biological replicates within a condition should use the same `peak_mode`
- IDR is only attempted for **narrow** conditions with at least two replicates

## Notes on method choices

### Alignment
Bowtie2 remains a practical choice for standard short-read ChIP-seq because it is stable, fast, and well-supported in established ChIP workflows.

### Duplicate handling
Duplicates are marked first and then excluded from the filtered BAM used for downstream peak calling and signal track generation. Some special assays may warrant alternative duplicate policies.

### Blacklist filtering
Blacklist exclusion is treated as mandatory in practice for modern bulk ChIP-seq processing.

### Peak calling
MACS3 is used because it still provides strong support for both narrow and broad modes and remains standard in ChIP workflows.

### IDR
IDR is included as an **optional reproducibility layer** for narrow-peak experiments with two or more replicates. Broad histone marks usually rely more on pooled/broad calling plus downstream consistency checks than on classical IDR.

### Differential binding
The workflow uses a consensus peakset plus featureCounts/SAF quantification and DESeq2. This is a transparent, inspectable pattern that maps well onto many lab analyses, although specialized frameworks such as DiffBind or csaw may be preferable for certain designs.

## Expected outputs

Key outputs include:

- `results/bam/*.filtered.bam`
- `results/signal/*.bw`
- `results/peaks/<sample>/<sample>.peaks.bed`
- `results/peaks_pooled/<condition>/<condition>.pooled.peaks.bed`
- `results/consensus/all_conditions.consensus.bed`
- `results/counts/consensus_peaks.featureCounts.txt`
- `results/deseq2/*.tsv`
- `results/multiqc/multiqc_report.html`

## Run

```bash
cd chipseq
snakemake   --cores 16   --use-conda   --conda-frontend mamba   --rerun-incomplete   --printshellcmds   --show-failed-logs
```

## Configuration tips

- set `reference.bowtie2_index` to the **prefix** of the Bowtie2 index, not to a single `.bt2` file
- set `reference.blacklist_bed` to the correct blacklist for your genome build
- set `peakcalling.genome_size` to the MACS3 shorthand or effective size appropriate for your organism
- tune `filters.mapq` and `signal.normalization` for your project
- edit `contrasts.tsv` for the pairwise comparisons you want DESeq2 to run

## References

- Snakemake deployment and best practices
- MACS3 peak calling documentation
- ENCODE ChIP-seq standards and reproducibility guidance
- phantompeakqualtools
- preseq
- samtools / Picard / bedtools / deepTools
