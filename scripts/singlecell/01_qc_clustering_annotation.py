#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =============================================================================
# RECONSTRUCTED PIPELINE -- NOT THE ORIGINAL ANALYSIS CODE.
# Rebuilt from the manuscript Methods and archived intermediate tables. Re-run
# and cross-check against the archived outputs (OPLL_analysis/GSE241505_scRNA/)
# before publishing or citing this repository.
# =============================================================================
#
# GSE241505 single-cell RNA-seq: quality control, clustering, marker discovery,
# preliminary annotation, and OPLL-dominant cluster detection.
#
# Method (per manuscript Methods):
#   - AnnData from the merged count matrix; cell metadata parsed from sample names
#     (Lig_N_T* -> Control, Lig_P_T* -> OPLL)
#   - mitochondrial genes identified by "MT-" prefix
#   - QC: keep cells with >=200 and <=7000 detected genes and pct_counts_mt < 15
#   - remove genes detected in fewer than 3 cells
#   - raw counts stored in the counts layer; normalize_total(1e4) + log1p
#   - highly variable genes: seurat flavor, n_top_genes = 3000
#   - scale(max_value = 10); PCA (arpack); neighbors(n_neighbors = 12, n_pcs = 30)
#   - UMAP; Leiden clustering at resolution 0.5
#   - markers: Wilcoxon rank-sum (scanpy)
#   - preliminary annotation by canonical lineage marker scoring
#   - OPLL-dominant cluster: >=10 cells and >=80% of cells from the OPLL group
#
# Usage:  python 01_qc_clustering_annotation.py
# =============================================================================

import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

## ---- Paths (EDIT THESE) -----------------------------------------------------
BASE = os.environ.get("OPLL_BASE", "/Users/penglei/Downloads/脊柱-生信分析")
COUNTS = os.path.join(BASE, "OPLL_downloads", "GSE241505", "GSE241505_Lig_merge_count.csv.gz")
OUT = os.path.join(BASE, "OPLL_analysis_code", "outputs", "singlecell")
TAB = os.path.join(OUT, "tables")
FIG = os.path.join(OUT, "figures")
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

## ---- Canonical lineage marker panels (preliminary annotation) ---------------
LINEAGE_PANELS = {
    "Fibroblast":   ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA", "THY1", "VIM"],
    "Osteogenic":   ["RUNX2", "SP7", "BGLAP", "ALPL", "SPP1", "IBSP"],
    "Chondrogenic": ["SOX9", "ACAN", "COL2A1", "COL11A1", "COMP", "MATN3"],
    "Immune":       ["PTPRC", "CD68", "CD14", "LYZ", "CD3D", "CD79A"],
    "Pericyte_SMC": ["ACTA2", "MYH11", "RGS5", "PDGFRB", "TAGLN"],
    "Proliferating":["MKI67", "TOP2A", "UBE2C", "CENPF", "BIRC5"],
}

## ---- Load ------------------------------------------------------------------
def load_anndata():
    df = pd.read_csv(COUNTS, index_col=0)
    adata = sc.AnnData(df.T)          # cells x genes
    adata.var_names_make_unique()
    # sample id = everything before the last "_" + barcode suffix pattern
    adata.obs["sample_id"] = [bc.rsplit("_", 1)[0] if "." in bc else bc
                              for bc in adata.obs_names]
    adata.obs["group"] = np.where(adata.obs["sample_id"].str.startswith("Lig_P"),
                                  "OPLL", "Control")
    return adata

## ---- QC --------------------------------------------------------------------
def quality_control(adata):
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None,
                               log1p=False, inplace=True)
    adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt"]].to_csv(
        os.path.join(TAB, "qc_metrics_raw.csv"))

    sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
                 jitter=0.4, multi_panel=True, groupby="group", show=False)
    plt.savefig(os.path.join(FIG, "QC_violin_by_group.png"), dpi=150, bbox_inches="tight")
    plt.close()
    sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", color="group", show=False)
    plt.savefig(os.path.join(FIG, "QC_scatter.png"), dpi=150, bbox_inches="tight")
    plt.close()

    adata.obs[["sample_id", "group"]].to_csv(os.path.join(TAB, "cell_metadata_raw.csv"))
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_cells(adata, max_genes=7000)
    adata = adata[adata.obs["pct_counts_mt"] < 15].copy()
    sc.pp.filter_genes(adata, min_cells=3)
    return adata

## ---- Clustering -------------------------------------------------------------
def cluster(adata):
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=3000)
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=12, n_pcs=30)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=0.5, key_added="leiden")
    return adata

## ---- Markers and annotation -------------------------------------------------
def markers_and_annotation(adata):
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
    all_markers = sc.get.rank_genes_groups_df(adata, group=None)
    all_markers.to_csv(os.path.join(TAB, "cluster_markers_all.csv"), index=False)
    top20 = (all_markers.sort_values(["group", "scores"], ascending=[True, False])
                        .groupby("group").head(20))
    top20.to_csv(os.path.join(TAB, "cluster_markers_top20.csv"), index=False)

    for ct, genes in LINEAGE_PANELS.items():
        usable = [g for g in genes if g in adata.raw.var_names]
        sc.tl.score_genes(adata, usable, score_name=f"score_{ct}")

    score_cols = [f"score_{ct}" for ct in LINEAGE_PANELS]
    scores = adata.obs.groupby("leiden")[score_cols].mean()
    scores["prelim_annotation"] = scores.idxmax(axis=1).str.replace("score_", "", regex=False)
    scores.index.name = "leiden"
    scores.to_csv(os.path.join(TAB, "cluster_marker_scores.csv"))
    scores[["prelim_annotation"]].to_csv(os.path.join(TAB, "cluster_preliminary_annotation.csv"))
    adata.obs["prelim_annotation"] = adata.obs["leiden"].map(scores["prelim_annotation"])
    return adata, scores

## ---- OPLL-dominant clusters -------------------------------------------------
def dominant_clusters(adata):
    comp = pd.crosstab(adata.obs["leiden"], adata.obs["group"])
    comp["n_cells"] = comp.sum(axis=1)
    comp["prop_OPLL"] = comp.get("OPLL", 0) / comp["n_cells"]
    comp["OPLL_dominant"] = (comp["n_cells"] >= 10) & (comp["prop_OPLL"] >= 0.8)
    comp.to_csv(os.path.join(TAB, "cluster_group_counts.csv"))
    return comp

## ---- Main -------------------------------------------------------------------
def main():
    adata = load_anndata()
    adata = quality_control(adata)
    print(f"cells retained: {adata.n_obs}, genes retained: {adata.n_vars}")

    adata = cluster(adata)
    adata.write(os.path.join(OUT, "GSE241505_processed.h5ad"))

    adata, scores = markers_and_annotation(adata)

    for color in ["leiden", "group", "sample_id", "prelim_annotation"]:
        sc.pl.umap(adata, color=color, show=False)
        plt.savefig(os.path.join(FIG, f"UMAP_by_{color}.png"), dpi=150, bbox_inches="tight")
        plt.close()
    sc.pl.heatmap(adata, all_markers_top(adata), groupby="leiden",
                  standard_scale="var", show=False)
    plt.savefig(os.path.join(FIG, "marker_heatmap_by_cluster.png"), dpi=150, bbox_inches="tight")
    plt.close()

    comp = dominant_clusters(adata)
    print(comp)
    print(f"OPLL-dominant clusters: {list(comp.index[comp['OPLL_dominant']])}")


def all_markers_top(adata, n=10):
    df = sc.get.rank_genes_groups_df(adata, group=None)
    return (df.sort_values(["group", "scores"], ascending=[True, False])
              .groupby("group").head(n)["names"].unique().tolist())


if __name__ == "__main__":
    main()
