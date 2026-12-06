#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =============================================================================
# RECONSTRUCTED PIPELINE -- NOT THE ORIGINAL ANALYSIS CODE.
# Rebuilt from the manuscript Methods and archived intermediate tables. Re-run
# and cross-check against OPLL_analysis/integrative_results/ before release.
# =============================================================================
#
# Cell-cell communication analysis (CellChat-style, curated ligand-receptor
# scoring) restricted to OPLL-dominant clusters.
#
# Method (per manuscript Methods):
#   - a cell type became "OPLL-dominant" when it held >=10 cells and >=80% of
#     its cells originated from the OPLL group
#   - communication analysis was focused on OPLL cells from those dominant clusters
#   - a curated human ligand-receptor database was used; multicomponent ligands or
#     receptors were decomposed into their constituent genes
#   - within each sender/receiver cluster, mean expression and expression
#     prevalence were calculated
#   - an interaction was retained only when both ligand and receptor components
#     were present and each side had >=10% expressing cells
#   - communication strength = ligand mean expression x receptor mean expression
#   - pairwise tables, top-ranked ligand-receptor interactions and pathway-level
#     aggregated scores were derived from these strengths
#   - communication strength is a prioritization metric, not an inferential statistic
#
# NOTE: The curated LR list below is an illustrative compact set reproducing the
# reported ECM-adhesion axes. Supply the full curated database via LR_TABLE.
#
# Usage:  python 04_cell_communication.py
# =============================================================================

import os
import numpy as np
import pandas as pd
import scanpy as sc

BASE = os.environ.get("OPLL_BASE", "/Users/penglei/Downloads/脊柱-生信分析")
IN_H5AD = os.path.join(BASE, "OPLL_analysis_code", "outputs", "singlecell", "GSE241505_processed.h5ad")
OUT = os.path.join(BASE, "OPLL_analysis_code", "outputs", "communication")
TAB = os.path.join(OUT, "tables")
os.makedirs(TAB, exist_ok=True)

# Optional: path to a full curated LR table with columns pathway_name, ligand, receptor
LR_TABLE = os.environ.get("OPLL_LR_TABLE", "")

# Illustrative curated LR pairs (pathway, ligand genes, receptor genes); "&" = complex
LR_PAIRS = [
    ("COLLAGEN", ["COL1A1"], ["CD44"]),
    ("COLLAGEN", ["COL1A2"], ["CD44"]),
    ("COLLAGEN", ["COL1A1"], ["ITGA11", "ITGB1"]),
    ("COLLAGEN", ["COL1A2"], ["ITGA11", "ITGB1"]),
    ("FN1",      ["FN1"],    ["CD44"]),
    ("FN1",      ["FN1"],    ["ITGA11", "ITGB1"]),
    ("SPP1",     ["SPP1"],   ["CD44"]),
    ("PDGF",     ["PDGFA"],  ["PDGFRA", "PDGFRB"]),
    ("TGFB",     ["TGFB1", "TGFB3"], ["TGFBR1", "TGFBR2"]),
]

MIN_PREVALENCE = 0.10


def load_lr_pairs():
    if LR_TABLE and os.path.exists(LR_TABLE):
        db = pd.read_csv(LR_TABLE)
        return [(r.pathway_name, str(r.ligand).split("&"), str(r.receptor).split("&"))
                for r in db.itertuples()]
    return LR_PAIRS


def opll_dominant_clusters(adata):
    comp = pd.crosstab(adata.obs["leiden"], adata.obs["group"])
    comp["n_cells"] = comp.sum(axis=1)
    comp["prop_OPLL"] = comp.get("OPLL", 0) / comp["n_cells"]
    return list(comp.index[(comp["n_cells"] >= 10) & (comp["prop_OPLL"] >= 0.8)])


def cluster_stats(adata):
    """mean expression and fraction expressing per cluster (log-normalized X)."""
    genes = adata.var_names
    gidx = {g: i for i, g in enumerate(genes)}
    clusters = sorted(adata.obs["leiden"].unique(), key=int)
    mean_expr, frac_expr = {}, {}
    X = adata.X
    if not isinstance(X, np.ndarray):
        X = X.toarray()
    for c in clusters:
        mask = (adata.obs["leiden"] == c).values
        sub = X[mask]
        mean_expr[c] = sub.mean(axis=0)
        frac_expr[c] = (sub > 0).mean(axis=0)
    return gidx, clusters, mean_expr, frac_expr


def run_communication(adata, dominant, lr_pairs):
    gidx, clusters, mean_expr, frac_expr = cluster_stats(adata)
    rows = []
    for sender in clusters:
        for receiver in clusters:
            if sender not in dominant and receiver not in dominant:
                continue
            for pathway, ligs, recs in lr_pairs:
                ligs = [g for g in ligs if g in gidx]
                recs = [g for g in recs if g in gidx]
                if not ligs or not recs:
                    continue
                l_ok = all(frac_expr[sender][gidx[g]] >= MIN_PREVALENCE for g in ligs)
                r_ok = all(frac_expr[receiver][gidx[g]] >= MIN_PREVALENCE for g in recs)
                if not (l_ok and r_ok):
                    continue
                lig_mean = float(np.mean([mean_expr[sender][gidx[g]] for g in ligs]))
                rec_mean = float(np.mean([mean_expr[receiver][gidx[g]] for g in recs]))
                rows.append({
                    "sender_cluster": sender,
                    "receiver_cluster": receiver,
                    "pathway_name": pathway,
                    "interaction_symbol": f"{'+'.join(ligs)}^{'+'.join(recs)}",
                    "ligand_symbol": "+".join(ligs),
                    "receptor_symbol": "+".join(recs),
                    "ligand_expr": lig_mean,
                    "receptor_expr": rec_mean,
                    "score": lig_mean * rec_mean,
                })
    return pd.DataFrame(rows)


def pathway_scores(pairs):
    agg = (pairs.groupby("pathway_name")["score"].sum()
                .sort_values(ascending=False).reset_index())
    return agg


def main():
    adata = sc.read_h5ad(IN_H5AD)
    dominant = opll_dominant_clusters(adata)
    print(f"OPLL-dominant clusters: {dominant}")

    pairs = run_communication(adata, dominant, load_lr_pairs())
    pairs = pairs.sort_values("score", ascending=False)
    pairs.to_csv(os.path.join(TAB, "OPLL_cluster_communication_all_pairs.csv"), index=False)
    pairs.head(100).to_csv(os.path.join(TAB, "OPLL_cluster_communication_top100.csv"), index=False)

    pw = pathway_scores(pairs)
    pw.to_csv(os.path.join(TAB, "OPLL_communication_pathway_scores_top15.csv"), index=False)
    print(pw.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
