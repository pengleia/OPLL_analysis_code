# -*- coding: utf-8 -*-
# 任务1：从本地文件加载 GSE83569 和 GSE106253，映射基因名，验证核心基因
suppressMessages({
  library(GEOquery)
  library(limma)
})

out_dir <- Sys.getenv("OPLL_EXTVAL_DIR",
                      unset = "/Users/penglei/Downloads/脊柱-生信分析/因果分析与扩展验证_20261013")

core_genes <- c("POSTN", "ITGA11", "TGFB1", "CTGF", "COL1A1", "COL1A2", "FN1",
                "CD44", "RUNX2", "BMP4", "BMP2", "ENPP1", "SERPINE1", "TIMP1", "MMP9",
                "HES1", "HMGA1", "MSX1")

# ===== 从本地文件加载 =====
load_geo_local <- function(filepath) {
  gse <- getGEO(filename = filepath, GSEMatrix = TRUE, getGPL = FALSE)
  if (is.list(gse)) gse <- gse[[1]]
  gse
}

# ===== GSE83569: OPLL cells vs PLL cells (cyclic tensile strain) =====
cat("=== GSE83569 (OPLL cells) ===\n")
gse83569 <- load_geo_local(file.path(out_dir, "GSE83569_series_matrix.txt.gz"))
expr83569 <- exprs(gse83569)
pdata83569 <- pData(gse83569)
fdata83569 <- fData(gse83569)

cat("样本数:", ncol(expr83569), "探针数:", nrow(expr83569), "\n")
cat("rownames 前5:", head(rownames(expr83569), 5), "\n")

# 需要 GPL 平台映射 - 从 GEO 获取平台注释
# GSE83569 用 GPL16699 (Agilent-039494 SurePrint G3 Human GE v2 8x60K)
cat("\n下载 GPL16699 平台映射...\n")
gpl16699 <- getGEO("GPL16699", destdir = out_dir)
gpl_table <- Table(gpl16699)
# 找到基因符号列
symbol_col <- grep("gene symbol|Gene Symbol|Symbol", colnames(gpl_table), ignore.case = TRUE, value = TRUE)
cat("GPL16699 基因名列:", symbol_col[1], "\n")

# 映射探针到基因
probe_to_gene <- setNames(gpl_table[[symbol_col[1]]], gpl_table$ID)
mapped_genes <- probe_to_gene[rownames(expr83569)]
# 移除 NA 和空值
valid <- !is.na(mapped_genes) & mapped_genes != ""
expr83569_mapped <- expr83569[valid, ]
rownames(expr83569_mapped) <- mapped_genes[valid]
# 基因名去重（取平均表达）
if (any(duplicated(rownames(expr83569_mapped)))) {
  tmp <- aggregate(. ~ rownames(expr83569_mapped), data = as.data.frame(expr83569_mapped), FUN = mean)
  rownames(tmp) <- tmp[, 1]
  expr83569_mapped <- as.matrix(tmp[, -1])
}

cat("映射后基因数:", nrow(expr83569_mapped), "\n")

# 分组：OPLL (A/B/C) vs Control (CDH/PLL)
titles <- tolower(pdata83569$title)
is_opll <- grepl("opll", titles)
group83569 <- ifelse(is_opll, "OPLL", "Control")
cat("分组:\n"); print(table(group83569))

# 差异表达
common_genes <- intersect(core_genes, rownames(expr83569_mapped))
cat("核心基因命中:", length(common_genes), "/", length(core_genes), "\n")

if (length(common_genes) > 0) {
  expr_sub <- expr83569_mapped[common_genes, , drop = FALSE]
  group_factor <- factor(group83569, levels = c("Control", "OPLL"))
  design <- model.matrix(~ group_factor)
  fit <- lmFit(expr_sub, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  write.csv(tt, file.path(out_dir, "GSE83569_core_genes.csv"), row.names = FALSE)
  cat("GSE83569 核心基因 (OPLL vs Control):\n")
  print(tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")])
}

# ===== GSE106253: OLF =====
cat("\n=== GSE106253 (OLF) ===\n")
gse106253 <- load_geo_local(file.path(out_dir, "GSE106253_series_matrix.txt.gz"))
expr106253 <- exprs(gse106253)
pdata106253 <- pData(gse106253)

cat("样本数:", ncol(expr106253), "探针数:", nrow(expr106253), "\n")
cat("rownames 前5:", head(rownames(expr106253), 5), "\n")
cat("pData 列名:", colnames(pdata106253), "\n")
cat("样本标题:\n"); print(pdata106253$title)

# GPL 平台映射 GPL21827 (Agilent)
cat("\n下载 GPL21827 平台映射...\n")
gpl21827 <- getGEO("GPL21827", destdir = out_dir)
gpl_table2 <- Table(gpl21827)
symbol_col2 <- grep("gene symbol|Gene Symbol|Symbol", colnames(gpl_table2), ignore.case = TRUE, value = TRUE)
cat("GPL21827 基因名列:", symbol_col2[1], "\n")

probe_to_gene2 <- setNames(gpl_table2[[symbol_col2[1]]], gpl_table2$ID)
mapped_genes2 <- probe_to_gene2[rownames(expr106253)]
valid2 <- !is.na(mapped_genes2) & mapped_genes2 != ""
expr106253_mapped <- expr106253[valid2, ]
rownames(expr106253_mapped) <- mapped_genes2[valid2]
if (any(duplicated(rownames(expr106253_mapped)))) {
  expr106253_mapped <- aggregate(. ~ rownames(expr106253_mapped), data = as.data.frame(expr106253_mapped), FUN = mean)
  rownames(expr106253_mapped) <- expr106253_mapped[,1]
  expr106253_mapped <- as.matrix(expr106253_mapped[, -1])
}

cat("映射后基因数:", nrow(expr106253_mapped), "\n")

# 分组 OLF vs Control
titles2 <- tolower(pdata106253$title)
is_olf <- grepl("olf|ossification", titles2)
group106253 <- ifelse(is_olf, "OLF", "Control")
cat("分组:\n"); print(table(group106253))

common_genes2 <- intersect(core_genes, rownames(expr106253_mapped))
cat("核心基因命中:", length(common_genes2), "/", length(core_genes), "\n")

if (length(common_genes2) > 0) {
  expr_sub2 <- expr106253_mapped[common_genes2, , drop = FALSE]
  group_factor2 <- factor(group106253, levels = c("Control", "OLF"))
  design2 <- model.matrix(~ group_factor2)
  fit2 <- lmFit(expr_sub2, design2)
  fit2 <- eBayes(fit2)
  tt2 <- topTable(fit2, coef = 2, number = Inf, sort.by = "none")
  tt2$gene <- rownames(tt2)
  write.csv(tt2, file.path(out_dir, "GSE106253_core_genes.csv"), row.names = FALSE)
  cat("GSE106253 核心基因 (OLF vs Control):\n")
  print(tt2[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")])
}

cat("\n=== 完成 ===\n")
