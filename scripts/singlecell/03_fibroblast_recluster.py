#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =============================================================================
# RECONSTRUCTED PIPELINE -- NOT THE ORIGINAL ANALYSIS CODE.
# Rebuilt from the manuscript Methods and archived intermediate tables. Re-run
# and cross-check against OPLL_analysis/fibro_recluster/ before release.
# =============================================================================
#
# Fibroblast-focused reclustering, refined state annotation, and fine pseudotime.
#
# Method (per manuscript Methods):
#   - fibroblast-related cells extracted from clusters 0,1,2,3,4,6 and reclustered
#   - HVG n_top_genes = 2500; scale; PCA; neighbors(n_neighbors = 12, n_pcs = 20)
#   - UMAP; Leiden reclustering at resolution 0.45
#   - markers: Wilcoxon rank-sum (scanpy)
#   - refined states assigned by gene-set scoring over predefined state panels
#   - diffusion pseudotime recalculated with control-derived homeostatic
#     fibroblasts as the preferred root state
#   - fine-pseudotime-associated genes ranked by Spearman correlation
#
# NOTE: The seven refined state panels below were recovered from the archived
# interpretation file (manual_annotation_interpretation.md). Verify the exact
# panel membership against the original analysis before release.
#
# Usage:  python 03_fibroblast_recluster.py
# =============================================================================

import os
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.environ.get("OPLL_BASE", "/Users/penglei/Downloads/脊柱-生信分析")
IN_H5AD = os.path.join(BASE, "OPLL_analysis_code", "outputs", "singlecell", "GSE241505_processed.h5ad")
OUT = os.path.join(BASE, "OPLL_analysis_code", "outputs", "fibro_recluster")
TAB = os.path.join(OUT, "tables")
FIG = os.path.join(OUT, "figures")
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

PARENT_CLUSTERS = ["0", "1", "2", "3", "4", "6"]

# Seven refined fibroblast-state marker panels (see header NOTE)
STATE_PANELS = {
    "homeostatic_fibroblast":              ["SFRP4", "GAS6", "FMOD", "MOXD1"],
    "ECM_regulatory_fibroblast":           ["CCDC80", "CTGF", "DCN", "LUM", "THBS1", "COL12A1"],
    "ligament_matrix_fibroblast":          ["THBS2", "SMOC2", "COL8A2", "CDH11", "ECM2", "ITGA11"],
    "activated_inflammatory_ECM_fibroblast": ["IFI6", "ISG15", "OAS3", "PDGFA", "TNC", "MMP1"],
    "activated_biosynthetic_fibroblast":   ["LGALS1", "RPLP0", "RPS2", "RPL13A", "RPS18", "RPL8"],
    "metabolic_stress_fibroblast":         ["SCD", "INSIG1", "DBI", "FASN", "ACACA", "HMGCR"],
    "cycling_fibroblast":                  ["MKI67", "UBE2C", "CENPF", "BIRC5", "TOP2A", "ASPM"],
}

# Manual subcluster -> state mapping recovered from Supplementary Table 4B
MANUAL_MAP = {
    "4": "homeostatic_fibroblast",
    "1": "ECM_regulatory_fibroblast",
    "2": "ligament_matrix_fibroblast",
    "0": "activated_inflammatory_ECM_fibroblast",
    "3": "activated_biosynthetic_fibroblast",
    "5": "metabolic_stress_fibroblast",
    "6": "cycling_fibroblast",
}


def extract_fibroblasts(in_h5ad=IN_H5AD):
    adata = sc.read_h5ad(in_h5ad)
    keep = (adata.obs["leiden"].isin(PARENT_CLUSTERS))
    if "prelim_annotation" in adata.obs:
        keep &= adata.obs["prelim_annotation"].isin(["Fibroblast", "Unclear"])
    adata = adata[keep].copy()
    adata.obs["parent_cluster"] = adata.obs["leiden"]
    return adata


def recluster(adata):
    sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=2500)
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=12, n_pcs=20)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=0.45, key_added="fibro_subcluster")
    return adata


def annotate_states(adata):
    for state, genes in STATE_PANELS.items():
        usable = [g for g in genes if g in adata.var_names]
        sc.tl.score_genes(adata, usable, score_name=f"score_{state}")
    score_cols = [f"score_{s}" for s in STATE_PANELS]
    scores = adata.obs.groupby("fibro_subcluster")[score_cols].mean()
    scores["assigned_state"] = scores.idxmax(axis=1).str.replace("score_", "", regex=False)
    scores.index.name = "fibro_subcluster"
    scores.to_csv(os.path.join(TAB, "fibro_subcluster_state_scores.csv"))

    manual = pd.Series(MANUAL_MAP, name="manual_fibro_state")
    manual.index.name = "fibro_subcluster"
    manual.to_csv(os.path.join(TAB, "fibro_subcluster_manual_annotation.csv"))
    adata.obs["manual_fibro_state"] = adata.obs["fibro_subcluster"].map(manual)
    return adata


def fine_pseudotime(adata):
    sc.tl.diffmap(adata)
    roots = adata.obs.index[(adata.obs["group"] == "Control") &
                            (adata.obs["manual_fibro_state"] == "homeostatic_fibroblast")]
    root = roots[0] if len(roots) else adata.obs.index[adata.obs["group"] == "Control"][0]
    adata.uns["iroot"] = int(np.where(adata.obs_names == root)[0][0])
    sc.tl.dpt(adata)
    adata.obs["fine_pseudotime"] = adata.obs["dpt_pseudotime"]

    pt = adata.obs["fine_pseudotime"].values
    rho, pval = np.zeros(adata.n_vars), np.zeros(adata.n_vars)
    for i in range(adata.n_vars):
        rho[i], pval[i] = spearmanr(adata.X[:, i], pt)
    df = pd.DataFrame({"gene": adata.var_names, "spearman_rho": rho, "pvalue": pval})
    df = df.sort_values("pvalue").reset_index(drop=True)
    df["padj_proxy"] = (df["pvalue"] * len(df) / (df.index + 1)).clip(upper=1.0)
    df.sort_values("spearman_rho", ascending=False).to_csv(
        os.path.join(TAB, "fibro_genes_correlated_with_fine_pseudotime.csv"), index=False)
    return adata


def main():
    adata = extract_fibroblasts()
    print(f"fibroblast-related cells: {adata.n_obs}")
    adata = recluster(adata)
    sc.tl.rank_genes_groups(adata, "fibro_subcluster", method="wilcoxon")
    sc.get.rank_genes_groups_df(adata, group=None).to_csv(
        os.path.join(TAB, "fibro_subcluster_markers_all.csv"), index=False)
    adata = annotate_states(adata)
    adata = fine_pseudotime(adata)

    for color in ["fibro_subcluster", "group", "manual_fibro_state", "fine_pseudotime"]:
        sc.pl.umap(adata, color=color, show=False)
        plt.savefig(os.path.join(FIG, f"UMAP_{color}.png"), dpi=150, bbox_inches="tight")
        plt.close()
    adata.obs.to_csv(os.path.join(TAB, "fibro_recluster_cell_metadata_manual.csv"))
    adata.write(os.path.join(OUT, "fibro_recluster_processed.h5ad"))
    print("done")


if __name__ == "__main__":
    main()
