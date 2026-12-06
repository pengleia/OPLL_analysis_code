#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =============================================================================
# RECONSTRUCTED PIPELINE -- NOT THE ORIGINAL ANALYSIS CODE.
# Rebuilt from the manuscript Methods and archived intermediate tables. Re-run
# and cross-check against OPLL_analysis/SCENIC_full_results/ before release.
# =============================================================================
#
# Motif-pruned pySCENIC regulon analysis on the fibroblast-focused subset.
#
# Method (per manuscript Methods):
#   - input: the fibroblast-focused reclustered subset (raw count layer)
#   - expression matrix: per-cell scaling to 1e4 counts, log1p, genes detected
#     in at least 5 cells retained
#   - GRNBoost2 adjacency reused as the initial TF-target network
#   - modules_from_adjacencies with thresholds 0.75 and 0.9, top_n_targets = 50,
#     top_n_regulators = 5/10/50, min_genes = 20, rho_threshold = 0.03,
#     activating modules only
#   - cisTarget motif pruning with hg38 rankings:
#       rank_threshold = 1500, auc_threshold = 0.05, nes_threshold = 3.0,
#       motif_similarity_fdr = 0.001
#   - AUCell regulon activity (cell-by-cell)
#   - composite regulon ranking: z-scored late-vs-early state difference,
#     OPLL-vs-control difference, and Spearman correlation with fine pseudotime
#
# Database files (download separately, e.g. from resources.aertslab.org):
#   hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
#   hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
#   motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
#
# Usage:  python 01_pyscenic_motif_pruned.py
# =============================================================================

import os
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr

BASE = os.environ.get("OPLL_BASE", "/Users/penglei/Downloads/脊柱-生信分析")
IN_H5AD = os.path.join(BASE, "OPLL_analysis_code", "outputs", "fibro_recluster",
                       "fibro_recluster_processed.h5ad")
GRN_ADJ = os.environ.get("OPLL_GRN_ADJ", "")   # optional precomputed GRNBoost2 adjacency csv
OUT = os.path.join(BASE, "OPLL_analysis_code", "outputs", "scenic")
TAB = os.path.join(OUT, "tables")
os.makedirs(TAB, exist_ok=True)

RESOURCES = os.environ.get("SCENIC_RESOURCES", os.path.join(BASE, "scenic_resources"))
MOTIF_DBS = [
    os.path.join(RESOURCES, "hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"),
    os.path.join(RESOURCES, "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"),
]
MOTIF_ANNOT = os.path.join(RESOURCES, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")

# Module / pruning parameters (per Methods)
MODULE_THRESHOLDS = [0.75, 0.9]
TOP_N_TARGETS = 50
TOP_N_REGULATORS = [5, 10, 50]
MIN_GENES = 20
RHO_THRESHOLD = 0.03
RANK_THRESHOLD = 1500
AUC_THRESHOLD = 0.05
NES_THRESHOLD = 3.0
MOTIF_SIMILARITY_FDR = 0.001


def build_expression(in_h5ad=IN_H5AD, min_cells=5):
    adata = sc.read_h5ad(in_h5ad)
    # raw counts -> per-cell scaling to 1e4 -> log1p
    counts = adata.layers["counts"].copy() if "counts" in adata.layers else adata.X.copy()
    adata.X = counts
    sc.pp.filter_genes(adata, min_cells=min_cells)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    expr = pd.DataFrame(adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X,
                        index=adata.obs_names, columns=adata.var_names)
    return expr, adata.obs


def grn_adjacencies(expr):
    if GRN_ADJ and os.path.exists(GRN_ADJ):
        return pd.read_csv(GRN_ADJ)
    from arboreto.algo import grnboost2
    return grnboost2(expression_data=expr, tf_names="lambert2018", verbose=True)


def prune(db_paths, adjacencies, motif_annot, expr, exclude_mask=None):
    from ctxcore.rnkdb import FeatherRankingDatabase as RankingDatabase
    from pyscenic.utils import modules_from_adjacencies
    from pyscenic.prune import prune2df, df2regulons

    dbs = [RankingDatabase(fname=p, name=os.path.basename(p)) for p in db_paths]
    modules = list(modules_from_adjacencies(
        adjacencies, expr, thresholds=MODULE_THRESHOLDS,
        top_n_targets=TOP_N_TARGETS, top_n_regulators=TOP_N_REGULATORS,
        min_genes=MIN_GENES, rho_mask_dropouts=True, keep_only_activating=True))
    # modules_from_adjacencies already enforces rho filtering via rho_mask_dropouts
    df = prune2df(dbs, modules, motif_annot, rank_threshold=RANK_THRESHOLD,
                  auc_threshold=AUC_THRESHOLD, nes_threshold=NES_THRESHOLD,
                  motif_similarity_fdr=MOTIF_SIMILARITY_FDR)
    regulons = df2regulons(df)
    return df, regulons


def aucell_matrix(regulons, expr):
    from pyscenic.aucell import aucell
    auc = aucell(expr, regulons, num_workers=4)
    return auc


def summarise(auc, obs):
    # activity by refined fibroblast state and by disease group
    obs = obs.loc[auc.index]
    by_state = auc.groupby(obs["manual_fibro_state"]).mean()
    by_group = auc.groupby(obs["group"]).mean()
    by_state.to_csv(os.path.join(TAB, "motif_pruned_regulon_activity_by_fibro_state.csv"))
    by_group.to_csv(os.path.join(TAB, "motif_pruned_regulon_activity_by_group.csv"))
    return by_state, by_group


def composite_ranking(auc, obs):
    obs = obs.loc[auc.index]
    state = obs["manual_fibro_state"]
    late = auc[state.isin(["activated_inflammatory_ECM_fibroblast",
                           "activated_biosynthetic_fibroblast",
                           "metabolic_stress_fibroblast",
                           "cycling_fibroblast"])].mean()
    early = auc[state.isin(["homeostatic_fibroblast",
                            "ligament_matrix_fibroblast"])].mean()
    opll = auc[obs["group"] == "OPLL"].mean()
    ctrl = auc[obs["group"] == "Control"].mean()
    pt = obs["fine_pseudotime"].values if "fine_pseudotime" in obs else None

    rhos, pvals = [], []
    for reg in auc.columns:
        if pt is None:
            r, p = np.nan, np.nan
        else:
            r, p = spearmanr(auc[reg].values, pt)
        rhos.append(r); pvals.append(p)

    out = pd.DataFrame({
        "regulon": auc.columns,
        "late_minus_early": (late - early).values,
        "OPLL_minus_Control": (opll - ctrl).values,
        "spearman_rho_fine_pseudotime": rhos,
        "spearman_p_fine_pseudotime": pvals,
    })
    z = lambda s: (s - s.mean()) / s.std(ddof=0)
    out["z_late_minus_early"] = z(out["late_minus_early"])
    out["z_OPLL_minus_Control"] = z(out["OPLL_minus_Control"])
    out["z_spearman_rho_fine_pseudotime"] = z(out["spearman_rho_fine_pseudotime"])
    out["composite_score"] = out[["z_late_minus_early", "z_OPLL_minus_Control",
                                  "z_spearman_rho_fine_pseudotime"]].sum(axis=1)
    out = out.sort_values("composite_score", ascending=False)
    out.to_csv(os.path.join(TAB, "motif_pruned_regulon_summary_ranked.csv"), index=False)
    return out


def main():
    expr, obs = build_expression()
    adj = grn_adjacencies(expr)
    adj.to_csv(os.path.join(TAB, "grnboost2_adjacencies_reused.csv"), index=False)

    df, regulons = prune(MOTIF_DBS, adj, MOTIF_ANNOT, expr)
    df.to_csv(os.path.join(TAB, "motif_pruned_ctx_results.csv"), index=False)

    meta = pd.DataFrame([{"regulon": r.name, "TF": r.name.split("(")[0],
                          "n_targets": len(r.genes), "top_targets": ";".join(list(r.genes)[:10])}
                         for r in regulons])
    meta.to_csv(os.path.join(TAB, "motif_pruned_regulon_metadata.csv"), index=False)

    auc = aucell_matrix(regulons, expr)
    auc.to_csv(os.path.join(TAB, "motif_pruned_regulon_auc_matrix.csv"))
    summarise(auc, obs)
    ranked = composite_ranking(auc, obs)
    print(ranked.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
