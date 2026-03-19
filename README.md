# Snakemake Workflows For ChIP-seq, RNA-seq and ATAC-seq Updated/Modernized For 2026 From 2017

This repository provides three assay-specific, production-style Snakemake workflows for bulk **ChIP-seq**, **RNA-seq**, and **ATAC-seq**. The design aims to be modern, reproducible, cluster-friendly, and explicit about assay-specific quality control rather than collapsing everything into a minimal alignment → count → plot skeleton.

## Repository layout

```text
.
├── atacseq/
├── chipseq/
└── rnaseq/
```

Each assay folder contains:

- a `Snakefile`
- a `config.yaml`
- example metadata tables
- pinned Conda environments
- helper scripts
- method notes in the local `README.md`

## Philosophy

These workflows are intentionally opinionated:

- **Snakemake-first reproducibility** with environment pinning and explicit resources
- **Assay-specific QC** instead of generic BAM statistics alone
- **Replicate-aware analysis** and consensus outputs
- **Browser-ready signal tracks**
- **Downstream-ready matrices** for DESeq2-style differential analysis
- **Explicit notes** about where broad community practice differs by assay

## Assay summaries

### `chipseq/`
Highlights:

- FastQC + fastp preprocessing
- Bowtie2 alignment
- duplicate marking, mapping-quality filtering, blacklist filtering
- samtools stats, preseq complexity, cross-correlation QC
- MACS3 peak calling with narrow/broad mode support
- replicate pooling
- optional IDR for narrow-peak designs with >=2 biological replicates
- consensus peakset + featureCounts/SAF count matrix
- DESeq2 differential binding from consensus regions
- bigWig signal tracks and MultiQC

### `rnaseq/`
Highlights:

- FastQC + fastp preprocessing
- **Salmon selective-alignment quantification** against a decoy-aware gentrome
- **STAR genome alignment** for BAM-centric downstream QC and browser tracks
- featureCounts gene counts
- RSeQC metrics: infer_experiment, read_distribution, geneBody_coverage, junction_annotation, junction_saturation, TIN
- tximport matrices and DESeq2 differential expression
- bigWig signal tracks and MultiQC

### `atacseq/`
Highlights:

- FastQC + fastp preprocessing
- Bowtie2 alignment
- duplicate marking, mapping-quality filtering, mitochondrial filtering, blacklist filtering
- ATAC-specific fragment QC
- Tn5-shifted BAM for signal tracks
- MACS3 paired-end peak calling
- FRiP, TSS enrichment profile/metric, fragment-size diagnostics
- consensus peakset + featureCounts/SAF count matrix
- DESeq2 differential accessibility
- bigWig signal tracks and MultiQC

## Execution model

Run each workflow from its own assay directory. Example:

```bash
cd rnaseq
snakemake   --cores 16   --use-conda   --conda-frontend mamba   --rerun-incomplete   --printshellcmds   --show-failed-logs
```

For HPC execution, use a Snakemake profile or executor plugin appropriate to your site. The workflows are written to be straightforward to adapt to SLURM, LSF, SGE, Kubernetes, or cloud backends.

## Input expectations

All workflows expect the user to edit `config.yaml` and the sample metadata tables before running. The example metadata files are templates only.

Common assumptions:

- FASTQs are gzip-compressed
- references and annotations are user-supplied
- blacklist BEDs are assay/genome specific
- sample metadata use explicit `condition` values for downstream contrasts
- paired-end and single-end support is documented per assay; ATAC-seq is designed around paired-end data

## Why the RNA-seq workflow contains both Salmon and STAR

The RNA-seq workflow intentionally supports both transcript-centric quantification and genome-centric alignment. In current practice, Salmon selective alignment remains a strong default for expression quantification, while STAR-aligned BAMs are still useful for inspection, junction-aware QC, browser tracks, and downstream tools that require genomic alignments.

## Practical caveats

These workflows are designed to be *good enough to launch real projects quickly*, but you should still adapt them for:

- assay subtype and antibody biology
- reference build quirks
- spike-in normalization strategies
- strandness conventions
- institutional compute policies
- multi-factor experimental design beyond simple pairwise contrasts

## References used for the 2026 design

The pipeline choices and notes align with current official or primary documentation for Snakemake, MACS3, Salmon, deepTools, ENCODE assay standards, samtools, Picard, bedtools, RSeQC, fastp, MultiQC, preseq, and IDR. See the method notes inside each assay folder for assay-specific references.

`Teaching repository, i.e. these are study materials. Likely will be using Nextflow in the future, anyway.`
