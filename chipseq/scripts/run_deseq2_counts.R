#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("usage: run_deseq2_counts.R <featureCounts.txt> <samples.tsv> <contrasts.tsv> <outdir>")
}

counts_file <- args[1]
samples_file <- args[2]
contrasts_file <- args[3]
outdir <- args[4]

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
})

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts <- fread(counts_file, skip = 1)
meta <- fread(samples_file)

if (!"sample" %in% names(meta) || !"condition" %in% names(meta)) {
  stop("samples.tsv must contain at least: sample, condition")
}

count_cols <- names(counts)[7:ncol(counts)]
sample_names <- basename(count_cols)
sample_names <- sub("\\.filtered\\.bam$", "", sample_names)
sample_names <- sub("\\.bam$", "", sample_names)

mat <- as.matrix(counts[, ..count_cols])
mode(mat) <- "integer"
rownames(mat) <- counts$Geneid
colnames(mat) <- sample_names

meta <- as.data.frame(meta)
rownames(meta) <- meta$sample
meta <- meta[colnames(mat), , drop = FALSE]

if ("batch" %in% names(meta) && length(unique(meta$batch)) > 1) {
  design_formula <- ~ batch + condition
} else {
  design_formula <- ~ condition
}

dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = design_formula)
dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]
dds <- DESeq(dds)

norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
norm_counts$GeneID <- rownames(norm_counts)
fwrite(norm_counts, file.path(outdir, "normalized_counts.tsv"), sep = "\t")

contrasts <- fread(contrasts_file)
required <- c("contrast", "numerator", "denominator")
if (!all(required %in% names(contrasts))) {
  stop("contrasts.tsv must contain: contrast, numerator, denominator")
}

for (i in seq_len(nrow(contrasts))) {
  cn <- contrasts$contrast[i]
  num <- contrasts$numerator[i]
  den <- contrasts$denominator[i]
  res <- results(dds, contrast = c("condition", num, den))
  res <- as.data.frame(res[order(res$padj, res$pvalue), ])
  res$GeneID <- rownames(res)

  shrink_ok <- requireNamespace("apeglm", quietly = TRUE)
  if (shrink_ok) {
    coef_name <- paste0("condition_", num, "_vs_", den)
    if (coef_name %in% resultsNames(dds)) {
      shr <- tryCatch(
        lfcShrink(dds, coef = coef_name, type = "apeglm"),
        error = function(e) NULL
      )
      if (!is.null(shr)) {
        shr_df <- as.data.frame(shr[order(shr$padj, shr$pvalue), ])
        shr_df$GeneID <- rownames(shr_df)
        fwrite(shr_df, file.path(outdir, paste0(cn, ".lfcshrink.tsv")), sep = "\t")
      }
    }
  }

  fwrite(res, file.path(outdir, paste0(cn, ".results.tsv")), sep = "\t")
}
