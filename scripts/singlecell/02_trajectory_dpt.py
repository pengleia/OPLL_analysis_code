#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =============================================================================
# RECONSTRUCTED PIPELINE -- NOT THE ORIGINAL ANALYSIS CODE.
# Rebuilt from the manuscript Methods and archived intermediate tables. Re-run
# and cross-check against OPLL_analysis/pseudotime_qpcr/ before release.
# =============================================================================
#
# GSE241505 trajectory inference (diffusion pseudotime) and qPCR-candidate
# prioritization.
#
# Method (per manuscript Methods):
#   - analysis restricted to the focused compartments: clusters 0,1,2,3,4,6
#   - HVG reselected with n_top_genes = 2500; scale; PCA
#   - neighbors(n_neighbors = 12, n_pcs = 20); UMAP; diffusion map
#   - DPT with a control-derived cluster-0 cell as root (fallback: first control cell)
#   - gene-pseudotime associations by Spearman correlation, plus a BH-style proxy
#   - qPCR candidates integrated from core-gene priority, positive pseudotime
#     association, and biological interpretability
#
# Usage:  python 02_trajectory_dpt.py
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
OUT = os.path.join(BASE, "OPLL_analysis_code", "outputs", "pseudotime")
TAB = os.path.join(OUT, "tables")
FIG = os.path.join(OUT, "figures")
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

FOCUS_CLUSTERS = ["0", "1", "2", "3", "4", "6"]


def load_focus(in_h5ad=IN_H5AD):
    adata = sc.read_h5ad(in_h5ad)
    adata = adata[adata.obs["leiden"].isin(FOCUS_CLUSTERS)].copy()
    return adata


def trajectory(adata):
    sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=2500)
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=12, n_pcs=20)
    sc.tl.umap(adata)
    sc.tl.diffmap(adata)

    # root: control-derived cluster 0 cell if available, else first control cell
    candidates = adata.obs.index[(adata.obs["group"] == "Control") &
                                 (adata.obs["leiden"] == "0")]
    if len(candidates) == 0:
        root = adata.obs.index[adata.obs["group"] == "Control"][0]
    else:
        root = candidates[0]
    adata.uns["iroot"] = int(np.where(adata.obs_names == root)[0][0])
    sc.tl.dpt(adata)
    return adata


def gene_pseudotime(adata):
    pt = adata.obs["dpt_pseudotime"].values
    expr = adata.X
    genes = adata.var_names
    rho = np.full(len(genes), np.nan)
    pval = np.full(len(genes), np.nan)
    for i in range(len(genes)):
        r, p = spearmanr(expr[:, i], pt)
        rho[i], pval[i] = r, p
    df = pd.DataFrame({"gene": genes, "spearman_rho": rho, "pvalue": pval})
    # BH-style proxy from p-value ranking (per Methods)
    df = df.sort_values("pvalue").reset_index(drop=True)
    n = len(df)
    df["padj_proxy"] = df["pvalue"] * n / (df.index + 1)
    df["padj_proxy"] = df["padj_proxy"].clip(upper=1.0)
    df = df.sort_values("spearman_rho", ascending=False)
    df.to_csv(os.path.join(TAB, "genes_correlated_with_pseudotime.csv"), index=False)
    return df


def qpcr_candidates(df, top_n=20):
    short = df[df["spearman_rho"] > 0].head(top_n).copy()
    short.to_csv(os.path.join(TAB, "qPCR_candidate_genes_ranked.csv"), index=False)
    return short


def plots(adata):
    sc.pl.umap(adata, color="dpt_pseudotime", show=False)
    plt.savefig(os.path.join(FIG, "UMAP_pseudotime.png"), dpi=150, bbox_inches="tight")
    plt.close()
    sc.pl.umap(adata, color="group", show=False)
    plt.savefig(os.path.join(FIG, "pseudotime_by_group.png"), dpi=150, bbox_inches="tight")
    plt.close()
    adata.obs[["sample_id", "group", "leiden", "dpt_pseudotime"]].to_csv(
        os.path.join(TAB, "pseudotime_cell_metadata.csv"))


def main():
    adata = load_focus()
    adata = trajectory(adata)
    plots(adata)
    df = gene_pseudotime(adata)
    qpcr_candidates(df)
    adata.write(os.path.join(OUT, "GSE241505_pseudotime.h5ad"))
    print("top positive pseudotime genes:")
    print(df.head(10)[["gene", "spearman_rho", "padj_proxy"]].to_string(index=False))


if __name__ == "__main__":
    main()
