#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =============================================================================
# RECONSTRUCTED PIPELINE -- NOT THE ORIGINAL ANALYSIS CODE.
# Rebuilt from the manuscript Methods and archived intermediate tables. Re-run
# and cross-check against OPLL_analysis/SCENIC_full_results/ before release.
# =============================================================================
#
# GENIE3-style (ExtraTrees / tree-ensemble) regulatory network reconstruction
# and feed-forward TF -> ECM weight matrix.
#
# Method (per manuscript Methods):
#   - input: fibroblast-focused expression matrix (log1p normalized)
#   - candidate regulators: 197 transcription factors; candidate targets:
#     2000 highly variable genes plus 25 ECM / adhesion genes
#   - regulatory weights estimated with a tree-ensemble regressor (GENIE3-style,
#     ExtraTrees) per target gene
#   - adjacency table (TF, target, importance) exported in full
#   - a feed-forward weight matrix TF x ECM gene was assembled from the relevant
#     TF -> ECM edges
#
# NOTE: the GENIE3 network is a bipartite TF -> target graph; downstream
# "propagation" is a one-step direct regulatory projection, not graph propagation.
#
# Usage:  python 02_genie3_feedforward.py
# =============================================================================

import os
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.ensemble import ExtraTreesRegressor

BASE = os.environ.get("OPLL_BASE", "/Users/penglei/Downloads/脊柱-生信分析")
IN_H5AD = os.path.join(BASE, "OPLL_analysis_code", "outputs", "fibro_recluster",
                       "fibro_recluster_processed.h5ad")
TF_LIST = os.environ.get("OPLL_TF_LIST", os.path.join(BASE, "scenic_resources", "human_TF_list.txt"))
OUT = os.path.join(BASE, "OPLL_analysis_code", "outputs", "genie3")
TAB = os.path.join(OUT, "tables")
os.makedirs(TAB, exist_ok=True)

N_HVG = 2000
N_TF = 197
SEED = int(os.environ.get("OPLL_SEED", "0"))

# 25 ECM / adhesion genes probed for feed-forward regulation
ECM_GENES = [
    "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL8A1", "COL8A2",
    "COL11A1", "COL12A1", "FN1", "POSTN", "TNC", "THBS1", "THBS2", "SPP1", "IBSP",
    "CD44", "ITGA11", "ITGB1", "DCN", "LUM", "FMOD", "MMP1", "TGFBI",
]


def load_expression(in_h5ad=IN_H5AD):
    adata = sc.read_h5ad(in_h5ad)
    if "counts" in adata.layers:
        adata.X = adata.layers["counts"].copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    return pd.DataFrame(X, index=adata.obs_names, columns=adata.var_names)


def select_regulators(expr):
    if os.path.exists(TF_LIST):
        tfs = [l.strip() for l in open(TF_LIST) if l.strip()]
    else:
        tfs = [g for g in expr.columns]  # fallback: all genes (supply a TF list)
    tfs = [g for g in tfs if g in expr.columns]
    return tfs[:N_TF] if len(tfs) > N_TF else tfs


def select_targets(expr):
    # HVG selection then union with ECM genes
    ad_tmp = sc.AnnData(expr.values)
    ad_tmp.var_names = expr.columns
    sc.pp.highly_variable_genes(ad_tmp, flavor="seurat", n_top_genes=N_HVG)
    hvg = list(ad_tmp.var_names[ad_tmp.var["highly_variable"]])
    ecm = [g for g in ECM_GENES if g in expr.columns]
    return list(dict.fromkeys(hvg + ecm))


def genie3_weights(expr, regulators, targets, seed=SEED):
    rows = []
    for target in targets:
        y = expr[target].values
        X = expr[regulators].values
        model = ExtraTreesRegressor(n_estimators=1000, random_state=seed, n_jobs=-1)
        model.fit(X, y)
        imp = model.feature_importances_
        keep = imp > 0
        for tf, w in zip(np.array(regulators)[keep], imp[keep]):
            rows.append({"TF": tf, "target": target, "importance": float(w)})
    return pd.DataFrame(rows)


def feedforward_matrix(adj, regulators, ecm):
    ff = (adj[adj["target"].isin(ecm)]
          .pivot_table(index="TF", columns="target", values="importance", aggfunc="max")
          .reindex(index=regulators, columns=ecm))
    return ff


def main():
    expr = load_expression()
    regulators = select_regulators(expr)
    targets = select_targets(expr)
    print(f"regulators: {len(regulators)}, targets: {len(targets)}")

    adj = genie3_weights(expr, regulators, targets)
    adj.sort_values("importance", ascending=False).to_csv(
        os.path.join(TAB, "genie3_full_genome_adjacencies.csv"), index=False)

    ecm = [g for g in ECM_GENES if g in expr.columns]
    ff = feedforward_matrix(adj, regulators, ecm)
    ff.to_csv(os.path.join(TAB, "feedforward_TF_ECM_weight_matrix.csv"))

    top_edges = adj[adj["target"].isin(ecm)].sort_values("importance", ascending=False).head(100)
    top_edges.to_csv(os.path.join(TAB, "GENIE3_top_edges_ECM_genes.csv"), index=False)
    print("top feed-forward edges:")
    print(top_edges.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
