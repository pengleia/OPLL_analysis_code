# -*- coding: utf-8 -*-
# 任务1：下载并验证 GSE83569 (OPLL) 和 GSE106253 (OLF) 核心基因表达
suppressMessages({
  library(GEOquery)
  library(limma)
})

out_dir <- Sys.getenv("OPLL_EXTVAL_DIR",
                      unset = "/Users/penglei/Downloads/脊柱-生信分析/因果分析与扩展验证_20261013")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 核心基因列表
core_genes <- c("POSTN", "ITGA11", "TGFB1", "CTGF", "COL1A1", "COL1A2", "FN1",
                "CD44", "RUNX2", "BMP4", "BMP2", "ENPP1", "SERPINE1", "TIMP1", "MMP9",
                "HES1", "HMGA1", "MSX1")

results <- list()

# ===== GSE83569: OPLL microarray =====
cat("=== 下载 GSE83569 (OPLL) ===\n")
tryCatch({
  gse83569 <- getGEO("GSE83569", GSEMatrix = TRUE, getGPL = FALSE)
  if (is.list(gse83569)) gse83569 <- gse83569[[1]]
  expr83569 <- exprs(gse83569)
  pdata83569 <- pData(gse83569)
  fdata83569 <- fData(gse83569)

  cat("GSE83569 样本数:", ncol(expr83569), "基因数:", nrow(expr83569), "\n")
  cat("样本信息:\n")
  print(pdata83569[, grep("title|characteristics|group|source", colnames(pdata83569), ignore.case = TRUE)[1:min(5, ncol(pdata83569))]])

  # 提取基因符号
  gene_col <- grep("gene symbol|Gene Symbol|symbol", colnames(fdata83569), ignore.case = TRUE, value = TRUE)
  cat("基因名列:", gene_col, "\n")

  if (length(gene_col) > 0) {
    rownames(expr83569) <- fdata83569[[gene_col[1]]]
  }

  # 确定分组
  titles <- tolower(pdata83569$title)
  group83569 <- ifelse(grepl("opll|ossification|patient|case", titles), "OPLL", "Control")
  cat("分组:\n"); print(table(group83569))

  # 核心基因表达
  common_genes <- intersect(core_genes, rownames(expr83569))
  cat("核心基因命中:", length(common_genes), "/", length(core_genes), "\n")

  if (length(common_genes) > 0) {
    expr_sub <- expr83569[common_genes, , drop = FALSE]
    # 计算 log2FC (OPLL vs Control)
    group_factor <- factor(group83569, levels = c("Control", "OPLL"))
    design <- model.matrix(~ group_factor)
    fit <- lmFit(expr_sub, design)
    fit <- eBayes(fit)
    tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
    tt$gene <- rownames(tt)
    results$GSE83569 <- tt
    write.csv(tt, file.path(out_dir, "GSE83569_core_genes.csv"), row.names = FALSE)
    cat("GSE83569 核心基因结果:\n")
    print(tt[, c("gene", "logFC", "P.Value", "adj.P.Val")])
  }
}, error = function(e) cat("GSE83569 错误:", conditionMessage(e), "\n"))

# ===== GSE106253: OLF =====
cat("\n=== 下载 GSE106253 (OLF) ===\n")
tryCatch({
  gse106253 <- getGEO("GSE106253", GSEMatrix = TRUE, getGPL = FALSE)
  if (is.list(gse106253)) gse106253 <- gse106253[[1]]
  expr106253 <- exprs(gse106253)
  pdata106253 <- pData(gse106253)
  fdata106253 <- fData(gse106253)

  cat("GSE106253 样本数:", ncol(expr106253), "基因数:", nrow(expr106253), "\n")
  cat("样本信息:\n")
  print(pdata106253[, grep("title|characteristics|group|source", colnames(pdata106253), ignore.case = TRUE)[1:min(5, ncol(pdata106253))]])

  gene_col <- grep("gene symbol|Gene Symbol|symbol", colnames(fdata106253), ignore.case = TRUE, value = TRUE)
  cat("基因名列:", gene_col, "\n")

  if (length(gene_col) > 0) {
    rownames(expr106253) <- fdata106253[[gene_col[1]]]
  }

  titles <- tolower(pdata106253$title)
  group106253 <- ifelse(grepl("olf|ossification|patient|case", titles), "OLF", "Control")
  cat("分组:\n"); print(table(group106253))

  common_genes <- intersect(core_genes, rownames(expr106253))
  cat("核心基因命中:", length(common_genes), "/", length(core_genes), "\n")

  if (length(common_genes) > 0) {
    expr_sub <- expr106253[common_genes, , drop = FALSE]
    group_factor <- factor(group106253, levels = c("Control", "OLF"))
    design <- model.matrix(~ group_factor)
    fit <- lmFit(expr_sub, design)
    fit <- eBayes(fit)
    tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
    tt$gene <- rownames(tt)
    results$GSE106253 <- tt
    write.csv(tt, file.path(out_dir, "GSE106253_core_genes.csv"), row.names = FALSE)
    cat("GSE106253 核心基因结果:\n")
    print(tt[, c("gene", "logFC", "P.Value", "adj.P.Val")])
  }
}, error = function(e) cat("GSE106253 错误:", conditionMessage(e), "\n"))

cat("\n=== 完成 ===\n")
print(names(results))
