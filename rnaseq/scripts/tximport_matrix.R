#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("usage: tximport_matrix.R <samples.tsv> <tx2gene.tsv> <salmon_dir> <outdir>")
}

samples_file <- args[1]
tx2gene_file <- args[2]
salmon_dir <- args[3]
outdir <- args[4]

suppressPackageStartupMessages({
  library(data.table)
  library(tximport)
})

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

meta <- fread(samples_file)
tx2gene <- fread(tx2gene_file)

if (!all(c("sample") %in% names(meta))) {
  stop("samples.tsv must contain a sample column")
}
if (!all(c("transcript_id", "gene_id") %in% names(tx2gene))) {
  stop("tx2gene.tsv must contain transcript_id and gene_id columns")
}

files <- file.path(salmon_dir, meta$sample, "quant.sf")
names(files) <- meta$sample

txi_tx <- tximport(files, type = "salmon", txOut = TRUE, ignoreTxVersion = TRUE)
txi_gene <- tximport(
  files,
  type = "salmon",
  tx2gene = as.data.frame(tx2gene[, .(transcript_id, gene_id)]),
  ignoreTxVersion = TRUE
)

tx_counts <- as.data.frame(txi_tx$counts)
tx_counts$transcript_id <- rownames(tx_counts)
fwrite(tx_counts, file.path(outdir, "transcript_counts.tsv"), sep = "\t")

tx_abund <- as.data.frame(txi_tx$abundance)
tx_abund$transcript_id <- rownames(tx_abund)
fwrite(tx_abund, file.path(outdir, "transcript_tpm.tsv"), sep = "\t")

gene_counts <- as.data.frame(txi_gene$counts)
gene_counts$gene_id <- rownames(gene_counts)
fwrite(gene_counts, file.path(outdir, "gene_counts.tsv"), sep = "\t")

gene_abund <- as.data.frame(txi_gene$abundance)
gene_abund$gene_id <- rownames(gene_abund)
fwrite(gene_abund, file.path(outdir, "gene_tpm.tsv"), sep = "\t")
