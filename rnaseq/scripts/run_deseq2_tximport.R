#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop("usage: run_deseq2_tximport.R <samples.tsv> <tx2gene.tsv> <contrasts.tsv> <salmon_dir> <outdir>")
}

samples_file <- args[1]
tx2gene_file <- args[2]
contrasts_file <- args[3]
salmon_dir <- args[4]
outdir <- args[5]

suppressPackageStartupMessages({
  library(data.table)
  library(tximport)
  library(DESeq2)
})

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

meta <- as.data.frame(fread(samples_file))
tx2gene <- as.data.frame(fread(tx2gene_file))
contrasts <- fread(contrasts_file)

if (!all(c("sample", "condition") %in% names(meta))) {
  stop("samples.tsv must contain at least sample and condition")
}
if (!all(c("transcript_id", "gene_id") %in% names(tx2gene))) {
  stop("tx2gene.tsv must contain transcript_id and gene_id")
}
if (!all(c("contrast", "numerator", "denominator") %in% names(contrasts))) {
  stop("contrasts.tsv must contain contrast, numerator, denominator")
}

files <- file.path(salmon_dir, meta$sample, "quant.sf")
names(files) <- meta$sample

txi <- tximport(
  files,
  type = "salmon",
  tx2gene = tx2gene[, c("transcript_id", "gene_id")],
  ignoreTxVersion = TRUE
)

rownames(meta) <- meta$sample

if ("batch" %in% names(meta) && length(unique(meta$batch)) > 1) {
  design_formula <- ~ batch + condition
} else {
  design_formula <- ~ condition
}

dds <- DESeqDataSetFromTximport(txi, colData = meta, design = design_formula)
dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]
dds <- DESeq(dds)

norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
norm_counts$gene_id <- rownames(norm_counts)
fwrite(norm_counts, file.path(outdir, "normalized_counts.tsv"), sep = "\t")

for (i in seq_len(nrow(contrasts))) {
  cn <- contrasts$contrast[i]
  num <- contrasts$numerator[i]
  den <- contrasts$denominator[i]
  res <- results(dds, contrast = c("condition", num, den))
  res <- as.data.frame(res[order(res$padj, res$pvalue), ])
  res$gene_id <- rownames(res)
  fwrite(res, file.path(outdir, paste0(cn, ".results.tsv")), sep = "\t")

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
        shr_df$gene_id <- rownames(shr_df)
        fwrite(shr_df, file.path(outdir, paste0(cn, ".lfcshrink.tsv")), sep = "\t")
      }
    }
  }
}
