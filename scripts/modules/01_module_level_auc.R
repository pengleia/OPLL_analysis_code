#!/usr/bin/env Rscript
# =============================================================================
# RECONSTRUCTED PIPELINE -- NOT THE ORIGINAL ANALYSIS CODE.
# Rebuilt from the manuscript Methods and archived intermediate tables. Re-run
# and cross-check against Supplementary_Table_11 before release.
# =============================================================================
#
# Module-level AUC scoring for the three compact signatures:
#   - POSTN-centered ECM module
#   - fibroblast-remodeling signature
#   - late-regulon signature
#
# Method (per manuscript Methods):
#   - for each dataset, a per-sample module score is computed as the mean
#     expression of the module genes (sample-level z-scored expression)
#   - disease-vs-control discrimination is summarised by the ROC AUC (pROC)
#   - signature membership below is a reconstruction; verify against the
#     archived definition (see OPLL_analysis_code/signature_genes.csv if present)
#
# Usage:  Rscript 01_module_level_auc.R
# =============================================================================

suppressWarnings(suppressMessages(library(pROC)))

BASE <- Sys.getenv("OPLL_BASE", unset = "/Users/penglei/Downloads/脊柱-生信分析")
OUT_DIR <- file.path(BASE, "OPLL_analysis_code", "outputs", "modules")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- Signature gene sets (verify against archive) ---------------------------
SIGNATURES <- list(
  POSTN_centered_ECM_module = c("POSTN", "COL1A1", "COL1A2", "COL3A1", "FN1",
                                "TNC", "THBS1", "SPP1", "IBSP", "ITGA11",
                                "CD44", "ITGB1", "TGFBI"),
  fibroblast_remodeling_signature = c("POSTN", "COL1A1", "COL1A2", "FN1", "DCN",
                                      "LUM", "FMOD", "THBS2", "COL12A1", "MMP1",
                                      "CCDC80", "CTGF", "PDGFA", "SFRP4", "IGFBP7"),
  late_regulon_signature = c("HES1", "HMGA1", "DRAP1", "CEBPG", "MSX1", "CREB1",
                             "MAFF", "KLF2", "KLF3", "CREM")
)

## Configurable module file (optional override)
SIG_FILE <- file.path(BASE, "OPLL_analysis_code", "signature_genes.csv")
if (file.exists(SIG_FILE)) {
  sig_df <- read.csv(SIG_FILE, stringsAsFactors = FALSE)
  SIGNATURES <- split(sig_df$gene, sig_df$module)
}

## ---- Dataset descriptors ----------------------------------------------------
# Each loader returns list(expr = genes x samples, group = named vector)
loaders <- list(
  GSE69787 = function() {
    f <- file.path(BASE, "OPLL_downloads", "GSE69787", "GSE69787_RNA_All_Counts.txt.gz")
    df <- read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
    rownames(df) <- make.unique(df[[1]])
    counts <- as.matrix(df[, -(1:2), drop = FALSE])
    list(expr = log2(t(t(counts) / colSums(counts)) * 1e6 + 1),
         group = ifelse(grepl("^OPLL", colnames(counts)), "OPLL", "Control"))
  },
  GSE188760 = function() {
    tarball <- file.path(BASE, "OPLL_downloads", "GSE188760", "GSE188760_RAW.tar")
    exdir <- file.path(tempdir(), "GSE188760_auc"); dir.create(exdir, showWarnings = FALSE, recursive = TRUE)
    utils::untar(tarball, exdir = exdir)
    files <- list.files(exdir, pattern = "genes\\.results\\.gz$", full.names = TRUE)
    mats <- lapply(files, function(f) {
      x <- read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
      tapply(x$expected_count, sub("^ENSG[0-9.]+_", "", x$gene_id), sum)
    })
    samples <- sub(".*_(O[0-9]+|C[0-9]+)\\.genes\\.results\\.gz$", "\\1", files)
    genes <- Reduce(intersect, lapply(mats, names))
    counts <- sapply(mats, function(v) v[genes]); colnames(counts) <- samples
    list(expr = log2(t(t(counts) / colSums(counts)) * 1e6 + 1),
         group = ifelse(grepl("^O", samples), "OPLL", "Control"))
  }
  # GSE188759 / GSE183752 loaders omitted: supply their processed matrices and
  # adapt the loader to reproduce the remaining Supplementary Table 11 rows.
)

DESCRIPTIONS <- c(GSE69787 = "discovery_cohort",
                  GSE188760 = "independent_OPLL_tissue",
                  GSE188759 = "chondrogenic_differentiation_model",
                  GSE183752 = "disease_neighborhood_tissue")

## ---- Module AUC -------------------------------------------------------------
module_score <- function(expr, genes) {
  present <- intersect(genes, rownames(expr))
  if (length(present) < 2) return(NULL)
  z <- t(scale(t(expr[present, , drop = FALSE])))
  z[!is.finite(z)] <- 0
  colMeans(z)
}

interpret_auc <- function(a) {
  if (is.na(a)) return("not_tested")
  if (a >= 0.9) return("perfect_discrimination")
  if (a >= 0.75) return("good_discrimination")
  if (a >= 0.6) return("moderate_discrimination")
  if (a <= 0.1) return("opposite_direction_heterogeneity")
  "weak_discrimination"
}

results <- list()
for (ds in names(loaders)) {
  obj <- loaders[[ds]]()
  for (mod in names(SIGNATURES)) {
    s <- module_score(obj$expr, SIGNATURES[[mod]])
    if (is.null(s)) {
      results[[length(results) + 1]] <- data.frame(
        module = mod, dataset = ds, dataset_description = DESCRIPTIONS[[ds]],
        AUC = NA_real_, interpretation = "not_tested")
      next
    }
    # direction: OPLL should have the higher score; report AUC as-is
    roc_obj <- pROC::roc(response = factor(obj$group, levels = c("Control", "OPLL")),
                         predictor = s, quiet = TRUE, direction = "<")
    a <- as.numeric(pROC::auc(roc_obj))
    results[[length(results) + 1]] <- data.frame(
      module = mod, dataset = ds, dataset_description = DESCRIPTIONS[[ds]],
      AUC = a, interpretation = interpret_auc(a))
  }
}

out <- do.call(rbind, results)
write.csv(out, file.path(OUT_DIR, "module_level_AUC_results.csv"), row.names = FALSE)
print(out)
