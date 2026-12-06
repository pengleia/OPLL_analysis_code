#!/usr/bin/env Rscript
# =============================================================================
# RECONSTRUCTED PIPELINE -- NOT THE ORIGINAL ANALYSIS CODE.
# This script was rebuilt from the manuscript Methods and the archived
# intermediate tables in the working directory. It is intended to document and
# reproduce the bulk differential-expression step. Re-run it and cross-check the
# output against the archived tables (OPLL_analysis/tables/*_bulkRNA_DEG_results.csv)
# before publishing or citing this repository.
# =============================================================================
#
# Bulk differential expression (GSE69787 discovery / GSE188760 trend validation)
#
# Method (per manuscript Methods):
#   - raw counts imported, genes detected (count > 0) in fewer than 2 samples removed
#   - library-size normalization to counts per million (CPM), log2(x + 1) transform
#   - group labels from sample naming (GSE69787: PLL-* = Control, OPLL-* = OPLL;
#     GSE188760: O* = OPLL, C* = Control)
#   - log2 fold change = mean(log2 CPM) OPLL - mean(log2 CPM) Control
#   - Welch's t test per gene, Benjamini-Hochberg FDR adjustment
#   - differentially expressed: padj < 0.05 and |log2FC| > 1
#   - PCA (sample-level z-score), volcano and heatmap for visualization
#
# Usage:  Rscript 01_bulk_differential_expression.R
# =============================================================================

suppressWarnings(suppressMessages({
  library(stats)
}))

## ---- Paths (EDIT THESE) -----------------------------------------------------
BASE     <- Sys.getenv("OPLL_BASE", unset = "/Users/penglei/Downloads/脊柱-生信分析")
DATA_DIR <- file.path(BASE, "OPLL_downloads")
OUT_DIR  <- file.path(BASE, "OPLL_analysis_code", "outputs", "bulk")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- Helpers ----------------------------------------------------------------
cpm_log2 <- function(counts) {
  cpm <- t(t(counts) / colSums(counts)) * 1e6
  log2(cpm + 1)
}

filter_expressed <- function(counts, min_samples = 2) {
  keep <- rowSums(counts > 0) >= min_samples
  counts[keep, , drop = FALSE]
}

diff_expr <- function(logexpr, group) {
  grp <- factor(group, levels = c("Control", "OPLL"))
  is_opll <- grp == "OPLL"
  m_opll <- rowMeans(logexpr[, is_opll, drop = FALSE])
  m_ctrl <- rowMeans(logexpr[, !is_opll, drop = FALSE])
  log2fc <- m_opll - m_ctrl

  pval <- apply(logexpr, 1, function(x) {
    suppressWarnings(tryCatch(
      t.test(x[is_opll], x[!is_opll])$p.value,
      error = function(e) 1
    ))
  })
  pval[is.na(pval)] <- 1
  padj <- p.adjust(pval, method = "BH")

  sig <- ifelse(!is.na(padj) & padj < 0.05 & log2fc > 1, "Up",
         ifelse(!is.na(padj) & padj < 0.05 & log2fc < -1, "Down", "NS"))

  data.frame(
    gene          = rownames(logexpr),
    mean_OPLL     = m_opll,
    mean_Control  = m_ctrl,
    log2FC        = log2fc,
    pvalue        = pval,
    padj          = padj,
    neglog10_padj = -log10(padj),
    significant   = sig,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

## ---- GSE69787 (single combined count matrix) --------------------------------
read_gse69787 <- function() {
  f <- file.path(DATA_DIR, "GSE69787", "GSE69787_RNA_All_Counts.txt.gz")
  df <- read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
  # first two columns are GeneID / GeneType; the remainder are samples
  rownames(df) <- make.unique(df[[1]])
  counts <- as.matrix(df[, -(1:2), drop = FALSE])
  group <- ifelse(grepl("^OPLL", colnames(counts)), "OPLL", "Control")
  list(counts = counts, group = group)
}

## ---- GSE188760 (per-sample RSEM *.genes.results.gz inside RAW.tar) ----------
read_gse188760 <- function() {
  tarball <- file.path(DATA_DIR, "GSE188760", "GSE188760_RAW.tar")
  exdir <- file.path(tempdir(), "GSE188760_raw")
  dir.create(exdir, showWarnings = FALSE, recursive = TRUE)
  utils::untar(tarball, exdir = exdir)
  files <- list.files(exdir, pattern = "genes\\.results\\.gz$", full.names = TRUE)

  mats <- lapply(files, function(f) {
    x <- read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
    # gene_id is ENSG<version>_<SYMBOL>; keep the gene symbol
    sym <- sub("^ENSG[0-9.]+_", "", x$gene_id)
    tapply(x$expected_count, sym, sum)
  })
  samples <- sub(".*_(O[0-9]+|C[0-9]+)\\.genes\\.results\\.gz$", "\\1", files)
  genes <- Reduce(intersect, lapply(mats, names))
  counts <- sapply(mats, function(v) v[genes])
  colnames(counts) <- samples
  group <- ifelse(grepl("^O", samples), "OPLL", "Control")
  list(counts = counts, group = group)
}

## ---- Visualization helpers --------------------------------------------------
make_plots <- function(results, logexpr, group, tag) {
  # PCA on sample-level z-scored genes
  z <- t(scale(t(logexpr)))
  z[!is.finite(z)] <- 0
  pca <- prcomp(t(z), center = TRUE, scale. = FALSE)
  pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  pdf(file.path(OUT_DIR, paste0(tag, "_PCA.pdf")), width = 5, height = 4.5)
  plot(pca$x[, 1], pca$x[, 2], col = ifelse(group == "OPLL", "firebrick", "steelblue"),
       pch = 19, xlab = paste0("PC1 (", pct[1], "%)"), ylab = paste0("PC2 (", pct[2], "%)"),
       main = paste0(tag, " - PCA"))
  text(pca$x[, 1], pca$x[, 2], labels = colnames(logexpr), pos = 3, cex = 0.7)
  legend("topright", legend = c("OPLL", "Control"), col = c("firebrick", "steelblue"), pch = 19, bty = "n")
  dev.off()

  # Volcano
  pdf(file.path(OUT_DIR, paste0(tag, "_volcano.pdf")), width = 5, height = 4.5)
  col <- ifelse(results$significant == "Up", "firebrick",
         ifelse(results$significant == "Down", "steelblue", "grey70"))
  plot(results$log2FC, results$neglog10_padj, col = col, pch = 20, cex = 0.5,
       xlab = "log2 fold change (OPLL vs Control)", ylab = "-log10 adjusted P",
       main = paste0(tag, " - volcano"))
  abline(v = c(-1, 1), lty = 2); abline(h = -log10(0.05), lty = 2)
  dev.off()

  # Heatmap of top variable significant genes (base graphics, top 50)
  top <- head(results[order(results$padj, -abs(results$log2FC)), "gene"], 50)
  top <- intersect(top, rownames(logexpr))
  if (length(top) > 2) {
    m <- logexpr[top, , drop = FALSE]
    mz <- t(scale(t(m))); mz[!is.finite(mz)] <- 0
    ord <- order(group)
    pdf(file.path(OUT_DIR, paste0(tag, "_heatmap.pdf")), width = 6, height = 8)
    image(t(mz[rev(seq_len(nrow(mz))), ord, drop = FALSE]),
          axes = FALSE, col = colorRampPalette(c("steelblue", "white", "firebrick"))(100),
          main = paste0(tag, " - top DE genes"))
    dev.off()
  }
}

## ---- Run --------------------------------------------------------------------
run_dataset <- function(loader, tag) {
  message("== ", tag, " ==")
  obj <- loader()
  counts <- filter_expressed(obj$counts, min_samples = 2)
  message("genes retained after filtering: ", nrow(counts))
  logexpr <- cpm_log2(counts)
  res <- diff_expr(logexpr, obj$group)
  write.csv(res, file.path(OUT_DIR, paste0(tag, "_DEG_results.csv")), row.names = FALSE)
  message(sprintf("Up: %d  Down: %d  NS: %d",
                  sum(res$significant == "Up"),
                  sum(res$significant == "Down"),
                  sum(res$significant == "NS")))
  make_plots(res, logexpr, obj$group, tag)
  invisible(res)
}

if (sys.nframe() == 0 || identical(environment(), globalenv())) {
  run_dataset(read_gse69787, "GSE69787")
  run_dataset(read_gse188760, "GSE188760")
}
