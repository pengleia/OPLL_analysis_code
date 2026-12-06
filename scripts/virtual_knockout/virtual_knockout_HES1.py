#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Virtual cell knockout of HES1 in the OPLL single-cell atlas (GSE241505).

Method
------
GENIE3 regulatory-network propagation (linear in-silico perturbation):
  * A directed TF -> target network is taken from the full-genome GENIE3 run
    (genie3_full_genome_adjacencies.csv, 197 TFs x 1976 targets, 367,750 edges).
  * For every target g the regulatory weights are normalised across its
    incoming TFs:  w(t,g) = I(t,g) / sum_t' I(t',g),   with sum_t w(t,g) = 1.
  * A virtual knockout of TF t in cell c is realised by moving its expression
    from its observed log1p level X[t,c] to (1-k)*X[t,c]  (k = knockdown
    fraction, k = 1 -> full knockout).
  * The predicted absolute change of every target is propagated along the
    network, per cell:
        direct (1-hop):    dX[g,c] = w(t,g) * ( X_ko[t,c] - X[t,c] )
        extended (2-hop):  + M @ (M @ e0)     (M[g,t] = w(t,g))
  * The analyses focus on a 12-gene ECM / adhesion module
    (COL1A1, COL1A2, FN1, CD44, ITGA11, ITGB1, POSTN, COL4A1, COL4A2,
     TGFBI, SPP1, IBSP) that carries the POSTN-centred feed-forward axis.

Inputs (read-only)
------------------
  OPLL_analysis/GSE241505_scRNA/GSE241505_processed.h5ad          (raw/X log1p)
  OPLL_analysis/SCENIC_full_results/tables/genie3_full_genome_adjacencies.csv
  OPLL_analysis/fibro_recluster/tables/fibro_recluster_cell_metadata.csv

Outputs
-------
  虚拟细胞敲除_HES1/tables/*.csv
  虚拟细胞敲除_HES1/figures/VirtualKO_HES1_6panel.{png,tif}
"""
import os
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

# ----------------------------------------------------------------------------- paths
BASE = os.environ.get("OPLL_BASE", "/Users/penglei/Downloads/脊柱-生信分析")
H5AD = f"{BASE}/OPLL_analysis/GSE241505_scRNA/GSE241505_processed.h5ad"
GENIE3 = f"{BASE}/OPLL_analysis/SCENIC_full_results/tables/genie3_full_genome_adjacencies.csv"
FIBROMETA = f"{BASE}/OPLL_analysis/fibro_recluster/tables/fibro_recluster_cell_metadata.csv"
OUT = f"{BASE}/虚拟细胞敲除_HES1"
TDIR = os.path.join(OUT, "tables")
FDIR = os.path.join(OUT, "figures")
os.makedirs(TDIR, exist_ok=True)
os.makedirs(FDIR, exist_ok=True)

TARGET_TF = "HES1"
ECM = ["COL1A1", "COL1A2", "FN1", "CD44", "ITGA11", "ITGB1",
       "POSTN", "COL4A1", "COL4A2", "TGFBI", "SPP1", "IBSP"]

# ----------------------------------------------------------------------------- style
for cand in ["Arial", "Helvetica", "Arial Unicode MS"]:
    try:
        font_manager.findfont(font_manager.FontProperties(family=cand), fallback_to_default=False)
        FAMILY = cand
        break
    except Exception:
        FAMILY = "DejaVu Sans"
plt.rcParams.update({
    "font.family": FAMILY,
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "figure.dpi": 300,
})
C_OPLL, C_CTRL, C_HL, C_POS, C_NEG = "#C0392B", "#2E5A88", "#E8A33D", "#B4436C", "#5B8DB8"

# ----------------------------------------------------------------------------- load
print("[1] loading expression + network ...")
a = ad.read_h5ad(H5AD)
X = np.asarray(a.raw.X, dtype=np.float64)            # (cells, genes) log1p
genes = np.asarray(a.raw.var_names)
gidx = {g: i for i, g in enumerate(genes)}
obs = a.obs.copy()
n_cells = X.shape[0]

net = pd.read_csv(GENIE3)
net["w"] = net["importance"] / net.groupby("target")["importance"].transform("sum")

tfs = sorted(net["TF"].unique())
tgts = sorted(net["target"].unique())
G = sorted(set(tfs) | set(tgts))
gi = {g: i for i, g in enumerate(G)}
rows = net["target"].map(gi).to_numpy()
cols = net["TF"].map(gi).to_numpy()
M = sp.csr_matrix((net["w"].to_numpy(), (rows, cols)), shape=(len(G), len(G)))

ecm_in = [g for g in ECM if g in gidx]
ecm_tgt = [g for g in ECM if g in gi]
x_hes1 = X[:, gidx[TARGET_TF]]                        # per cell, log1p
print(f"    cells={n_cells}  network genes={len(G)}  TFs={len(tfs)}  edges={len(net)}")
print(f"    ECM genes in expression={len(ecm_in)}/{len(ECM)}  in network={len(ecm_tgt)}")

# ----------------------------------------------------------------------------- 1. all-TF ranking (specificity)
print("[2] ranking all TFs by predicted down-regulation of the ECM module (full KO) ...")
rec = []
for t in tfs:
    if t not in gidx:
        continue
    base_t = X[:, gidx[t]].mean()
    if base_t <= 0:
        continue
    sub = net[net["TF"] == t]
    dsum = sum(w * base_t for w, tg in zip(sub["w"], sub["target"]) if tg in ecm_in)
    rec.append({"TF": t, "baseline_expr": base_t,
                "ECM_abs_drop": dsum, "ECM_genes_hit": int(sum(tg in ecm_in for tg in sub["target"]))})
rank = pd.DataFrame(rec).sort_values("ECM_abs_drop", ascending=False).reset_index(drop=True)
rank["rank"] = np.arange(1, len(rank) + 1)
rank.to_csv(f"{TDIR}/HES1_KO_allTF_ECM_ranking.csv", index=False)
hes1_rank = int(rank.loc[rank["TF"] == TARGET_TF, "rank"].iloc[0])
hes1_drop = float(rank.loc[rank["TF"] == TARGET_TF, "ECM_abs_drop"].iloc[0])
print(f"    HES1 rank = {hes1_rank}/{len(rank)}  (ECM abs drop = {hes1_drop:.4f})")

# ----------------------------------------------------------------------------- 2. dose-response
print("[3] HES1 dose-response (k = 0.25/0.50/0.75/1.00) ...")
dose_rows = []
for k in [0.25, 0.50, 0.75, 1.00]:
    d_hes1 = -k * x_hes1                                # per cell
    for g in ecm_in:
        w = float(net.loc[(net["TF"] == TARGET_TF) & (net["target"] == g), "w"].iloc[0])
        d = w * d_hes1
        base = X[:, gidx[g]].mean()
        dose_rows.append({"knockdown": k, "gene": g, "weight": w,
                          "baseline_expr": base, "delta_log1p": d.mean(),
                          "delta_pct": d.mean() / base * 100 if base > 0 else np.nan})
dose = pd.DataFrame(dose_rows)
dose.to_csv(f"{TDIR}/HES1_KO_dose_response.csv", index=False)
# primary table = full KO
primary = dose[dose["knockdown"] == 1.0].sort_values("delta_pct").reset_index(drop=True)
primary.to_csv(f"{TDIR}/HES1_KO_full_ECM_changes.csv", index=False)

# ----------------------------------------------------------------------------- 3. 2-hop propagation
print("[4] 2-hop network propagation ...")
e0 = np.zeros((len(G), n_cells))
e0[gi[TARGET_TF], :] = -x_hes1                          # full KO
e1 = M @ e0
e2 = M @ e1
hop = pd.DataFrame({
    "gene": ecm_in,
    "direct_1hop": [e1[gi[g]].mean() for g in ecm_in],
    "indirect_2hop": [e2[gi[g]].mean() for g in ecm_in],
})
hop["total"] = hop["direct_1hop"] + hop["indirect_2hop"]
hop["indirect_share_pct"] = hop["indirect_2hop"] / hop["total"] * 100
hop.to_csv(f"{TDIR}/HES1_KO_network_propagation.csv", index=False)

# per-cell direct delta matrix (12 genes)
Whes1 = np.array([float(net.loc[(net["TF"] == TARGET_TF) & (net["target"] == g), "w"].iloc[0])
                  for g in ecm_in])
dX = np.outer(x_hes1, Whes1) * (-1.0)                   # (cells, 12), full KO

# ----------------------------------------------------------------------------- 4. per-cell module shift
ecm_idx = [gidx[g] for g in ecm_in]
score_base = X[:, ecm_idx].mean(axis=1)
score_ko = (X[:, ecm_idx] + dX).mean(axis=1)
cell = pd.DataFrame({
    "cell": a.obs_names,
    "group": obs["group"].values,
    "celltype": obs["celltype_prelim"].values,
    "leiden": obs["leiden"].values,
    "HES1_expr": x_hes1,
    "ecm_score_baseline": score_base,
    "ecm_score_KO": score_ko,
    "ecm_score_delta": score_ko - score_base,
    "umap1": a.obsm["X_umap"][:, 0],
    "umap2": a.obsm["X_umap"][:, 1],
})
fmeta = pd.read_csv(FIBROMETA, index_col=0)
cell["fibro_state"] = fmeta["fibro_state"].reindex(a.obs_names).values
cell.to_csv(f"{TDIR}/HES1_KO_percell_scores.csv", index=False)

# group-level summaries
grp = cell.groupby(["group", "celltype"], observed=True).agg(
    n=("cell", "size"),
    HES1_expr=("HES1_expr", "mean"),
    ecm_baseline=("ecm_score_baseline", "mean"),
    ecm_KO=("ecm_score_KO", "mean"),
    ecm_delta=("ecm_score_delta", "mean")).reset_index()
grp.to_csv(f"{TDIR}/HES1_KO_by_group_celltype.csv", index=False)

fib = cell.dropna(subset=["fibro_state"])
grp_fib = fib.groupby(["fibro_state", "group"], observed=True).agg(
    n=("cell", "size"),
    HES1_expr=("HES1_expr", "mean"),
    ecm_baseline=("ecm_score_baseline", "mean"),
    ecm_KO=("ecm_score_KO", "mean"),
    ecm_delta=("ecm_score_delta", "mean")).reset_index()
grp_fib.to_csv(f"{TDIR}/HES1_KO_by_fibro_state.csv", index=False)

# consistency check vs the pooled Level-3 estimate (50% knockdown, w x 0.5)
lvl3 = {"COL4A1": -1.3, "COL4A2": -1.0, "ITGA11": -0.8, "POSTN": -0.6, "TGFBI": -0.6, "FN1": -0.5}
chk = dose[dose["knockdown"] == 0.5].set_index("gene")["delta_pct"].to_dict()
print("[5] consistency vs Level-3 pooled estimate (50% KD, %):")
for g, v in lvl3.items():
    if g in chk:
        print(f"    {g}: this={chk[g]:+.2f}%  level3={v:+.1f}%")

# ============================================================================= FIGURE
print("[6] plotting ...")
fig, axes = plt.subplots(2, 3, figsize=(13.2, 7.4))
fig.subplots_adjust(left=0.06, right=0.985, top=0.93, bottom=0.08, wspace=0.32, hspace=0.42)

# A. TF ranking -------------------------------------------------------------
ax = axes[0, 0]
top = rank.head(15).iloc[::-1]
cols_a = [C_HL if t == TARGET_TF else "#9AA7B4" for t in top["TF"]]
ax.barh(top["TF"], top["ECM_abs_drop"], color=cols_a, edgecolor="none")
ax.set_xlabel("Predicted ECM-module down-regulation\n(sum of $w_{t,g}\\cdot\\bar{X}_t$, log1p)")
ax.set_title("A  All-TF knockout screen", loc="left", fontweight="bold")
ax.text(0.98, 0.06, f"HES1 = rank {hes1_rank}/{len(rank)}", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=8, color=C_HL, fontweight="bold")

# B. per-gene absolute delta at full KO ------------------------------------
ax = axes[0, 1]
p = primary.sort_values("delta_log1p")
y = np.arange(len(p))
ax.barh(y, p["delta_log1p"] * 1000, color=C_NEG, edgecolor="none")
ax.set_yticks(y); ax.set_yticklabels(p["gene"], fontsize=8)
ax.axvline(0, color="k", lw=0.7)
ax.set_xlabel("Predicted change (log1p $\\times10^{-3}$, full knockout)")
ax.set_title("B  ECM module response", loc="left", fontweight="bold")
for yi, v in zip(y, p["delta_log1p"]):
    ax.text(v * 1000 - 0.15, yi, f"{v:.3f}", va="center", ha="right", fontsize=7, color="#333")

# C. dose-response lines (absolute) ---------------------------------------
ax = axes[0, 2]
key = list(primary.sort_values("delta_log1p").head(6)["gene"])
palette = ["#B4436C", "#C0392B", "#E8A33D", "#5B8DB8", "#2E5A88", "#6A8E3A"]
for gi_, g in enumerate(key):
    s = dose[dose["gene"] == g].sort_values("knockdown")
    ax.plot(s["knockdown"] * 100, s["delta_log1p"] * 1000, "-o", ms=4, lw=1.6,
            color=palette[gi_ % len(palette)], label=g)
ax.axhline(0, color="k", lw=0.7)
ax.set_xlabel("HES1 knockdown (%)"); ax.set_ylabel("ECM gene change (log1p $\\times10^{-3}$)")
ax.set_title("C  Dose-response", loc="left", fontweight="bold")
ax.legend(fontsize=7, frameon=False, ncol=2)

# D. per-cell delta by cell type (all 418 cells) --------------------------
ax = axes[1, 0]
order = ["Immune", "Proliferating", "Chondrogenic", "Fibroblast", "Unclear"]
order = [c for c in order if (cell["celltype"] == c).sum() > 0]
data = [cell.loc[cell["celltype"] == ct, "ecm_score_delta"].values * 1000 for ct in order]
bp = ax.boxplot(data, vert=True, patch_artist=True, widths=0.6,
                showfliers=False, medianprops=dict(color="k", lw=1.0))
for patch, cc in zip(bp["boxes"], ["#6A8E3A", "#2E5A88", "#E8A33D", "#C0392B", "#7F8C8D"]):
    patch.set_facecolor(cc); patch.set_alpha(0.55); patch.set_edgecolor("#333")
ax.axhline(0, color="k", lw=0.7)
ax.set_xticks(np.arange(1, len(order) + 1))
ax.set_xticklabels([f"{c}\n(n={(cell['celltype']==c).sum()})" for c in order], fontsize=7.5)
ax.set_ylabel("Predicted ECM module change ($\\times10^{-3}$)")
ax.set_title("D  Response by cell type", loc="left", fontweight="bold")

# E. per-cell delta by fibroblast state, split by group (n>=5) ------------
ax = axes[1, 1]
data, labels, colors = [], [], []
for st in sorted(fib["fibro_state"].dropna().unique(), reverse=True):
    for gp, cc in [("OPLL", C_OPLL), ("Control", C_CTRL)]:
        v = fib.loc[(fib.fibro_state == st) & (fib.group == gp), "ecm_score_delta"].values
        if len(v) >= 5:
            data.append(v * 1000)
            labels.append(f"{st.replace('_fibroblast','')}\n{gp} (n={len(v)})")
            colors.append(cc)
bp = ax.boxplot(data, vert=True, patch_artist=True, widths=0.6,
                showfliers=False, medianprops=dict(color="k", lw=1.0))
for patch, cc in zip(bp["boxes"], colors):
    patch.set_facecolor(cc); patch.set_alpha(0.55); patch.set_edgecolor("#333")
ax.axhline(0, color="k", lw=0.7)
ax.set_xticks(np.arange(1, len(labels) + 1)); ax.set_xticklabels(labels, fontsize=7.5)
ax.set_ylabel("Predicted ECM change ($\\times10^{-3}$)")
ax.set_title("E  Response by fibroblast state", loc="left", fontweight="bold")

# F. UMAP coloured by delta ------------------------------------------------
ax = axes[1, 2]
sc = ax.scatter(cell["umap1"], cell["umap2"], c=cell["ecm_score_delta"],
                cmap="RdBu_r", s=16, vmin=-abs(cell["ecm_score_delta"]).max(),
                vmax=abs(cell["ecm_score_delta"]).max(), edgecolor="none")
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
ax.set_title("F  Atlas map of KO effect", loc="left", fontweight="bold")
cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.03)
cb.set_label("Predicted ECM change (log1p)", fontsize=8)
cb.ax.tick_params(labelsize=7)

fig.savefig(f"{FDIR}/VirtualKO_HES1_6panel.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
# flatten to RGB (publication-ready) for both formats
from PIL import Image
for ext, kw in [("png", {}), ("tif", {"compression": "tiff_lzw"})]:
    im = Image.open(f"{FDIR}/VirtualKO_HES1_6panel.{ext}").convert("RGB")
    im.save(f"{FDIR}/VirtualKO_HES1_6panel.{ext}", dpi=(300, 300), **kw)

# ----------------------------------------------------------------------------- report
med = cell.groupby("celltype", observed=True)["ecm_score_delta"].mean().sort_values()
report = {
    "target": TARGET_TF, "knockdown": "full (100%)",
    "network_edges": int(len(net)), "network_TFs": len(tfs),
    "network_note": "GENIE3 network is bipartite (197 TFs vs 1976 targets, no overlap): "
                    "effects are direct TF->target only; no multi-step paths exist.",
    "HES1_rank_allTF": f"{hes1_rank}/{len(rank)}",
    "top_TF_ECM_drop": rank.head(5)[["TF", "ECM_abs_drop"]].round(4).to_dict("records"),
    "full_KO_gene_abs_delta": primary.set_index("gene")["delta_log1p"].round(4).to_dict(),
    "full_KO_gene_pct": primary.set_index("gene")["delta_pct"].round(3).to_dict(),
    "pct_note": "relative % is inflated for low-abundance genes (SPP1, IBSP); "
                "absolute log1p delta follows the normalised regulatory weight.",
    "mean_ecm_delta_by_celltype": med.round(4).to_dict(),
    "hes1_expr_by_group": cell.groupby("group", observed=True)["HES1_expr"].mean().round(3).to_dict(),
    "module_delta_mean": float(cell["ecm_score_delta"].mean()),
    "module_delta_OPLL": float(cell.loc[cell["group"] == "OPLL", "ecm_score_delta"].mean()),
    "module_delta_Control": float(cell.loc[cell["group"] == "Control", "ecm_score_delta"].mean()),
    "module_delta_inflammatory_fibro": float(fib.loc[fib.fibro_state == "inflammatory_fibroblast", "ecm_score_delta"].mean()),
    "module_delta_homeostatic_fibro": float(fib.loc[fib.fibro_state == "homeostatic_fibroblast", "ecm_score_delta"].mean()),
    "level3_consistency_50pct_KD": {g: {"this_pct": round(chk.get(g, float('nan')), 2), "level3_pct": v}
                                    for g, v in lvl3.items()},
}
import json
with open(f"{OUT}/virtual_knockout_HES1_summary.json", "w") as f:
    json.dump(report, f, indent=2)
print("\n=== SUMMARY ===")
print(json.dumps(report, indent=2))
print("\ndone ->", OUT)
