#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Extended virtual-cell knockout: multiple targets (incl. double knockouts),
two read-out modules, and a random-TF null model.

Targets : HES1, ID1, HMGA1, HES1+HMGA1, ID1+HMGA1, HES1+ID1
Modules : (1) ECM12        - COL1A1, COL1A2, FN1, CD44, ITGA11, ITGB1,
                             POSTN, COL4A1, COL4A2, TGFBI, SPP1, IBSP
          (2) POSTN_module - POSTN plus the matrix/ECM genes among its strongest
                             positive co-expression partners in OPLL cells
                             (POSTN_coexpression_OPLL.csv, rho>0.14, padj<1e-5):
                             TGFBI, EFEMP1, SCRG1, CEMIP, COL4A1, COL4A2,
                             HAPLN1, COL8A1, CLU, TNFAIP6, MFAP5, ELN,
                             COL11A1, MFAP4
Null    : 2000 random TF subsets of matching size -> empirical p and z-score.

Model (per cell c):  dX[g,c] = -sum_{t in T} w(t,g) * X[t,c]
  w(t,g) = GENIE3 importance normalised across the incoming TFs of g.
  Effects of different TFs are additive by construction (no epistasis inferred).
"""
import os, json
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from PIL import Image

BASE = os.environ.get("OPLL_BASE", "/Users/penglei/Downloads/脊柱-生信分析")
H5AD = f"{BASE}/OPLL_analysis/GSE241505_scRNA/GSE241505_processed.h5ad"
GENIE3 = f"{BASE}/OPLL_analysis/SCENIC_full_results/tables/genie3_full_genome_adjacencies.csv"
COEXP = f"{BASE}/因果分析与扩展验证_20261013/POSTN_coexpression_OPLL.csv"
OUT = f"{BASE}/虚拟细胞敲除_HES1/extended"
TDIR, FDIR = os.path.join(OUT, "tables"), os.path.join(OUT, "figures")
os.makedirs(TDIR, exist_ok=True); os.makedirs(FDIR, exist_ok=True)

TARGETS = {
    "HES1": ["HES1"], "ID1": ["ID1"], "HMGA1": ["HMGA1"],
    "HES1+HMGA1": ["HES1", "HMGA1"], "ID1+HMGA1": ["ID1", "HMGA1"], "HES1+ID1": ["HES1", "ID1"],
}
MODULES = {
    "ECM12": ["COL1A1", "COL1A2", "FN1", "CD44", "ITGA11", "ITGB1",
              "POSTN", "COL4A1", "COL4A2", "TGFBI", "SPP1", "IBSP"],
    "POSTN_module": ["POSTN", "TGFBI", "EFEMP1", "SCRG1", "CEMIP", "COL4A1", "COL4A2",
                     "HAPLN1", "COL8A1", "CLU", "TNFAIP6", "MFAP5", "ELN", "COL11A1", "MFAP4"],
}
N_NULL = 2000

for cand in ["Arial", "Helvetica", "Arial Unicode MS"]:
    try:
        font_manager.findfont(font_manager.FontProperties(family=cand), fallback_to_default=False)
        FAMILY = cand; break
    except Exception:
        FAMILY = "DejaVu Sans"
plt.rcParams.update({"font.family": FAMILY, "font.size": 9, "axes.linewidth": 0.8,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 300})
C_OPLL, C_CTRL = "#C0392B", "#2E5A88"

# ------------------------------------------------------------------ load
print("[1] loading ...")
a = ad.read_h5ad(H5AD)
X = np.asarray(a.raw.X, dtype=np.float64)
genes = np.asarray(a.raw.var_names)
gidx = {g: i for i, g in enumerate(genes)}
obs = a.obs
n_cells = X.shape[0]

net = pd.read_csv(GENIE3)
net["w"] = net["importance"] / net.groupby("target")["importance"].transform("sum")
all_tfs = sorted(net["TF"].unique())
tfs_expr = [t for t in all_tfs if t in gidx]                      # TFs with measured expression
print(f"    cells={n_cells}  TFs(total/measured)={len(all_tfs)}/{len(tfs_expr)}")

# normalised weight lookup: (TF, target) -> w
Wlook = {(r.TF, r.target): r.w for r in net.itertuples()}


def delta_matrix(targets, module):
    """(n_cells, n_module) predicted absolute log1p change for a target set."""
    mod = [g for g in module if g in gidx]
    D = np.zeros((n_cells, len(mod)))
    for t in targets:
        if t not in gidx:
            raise ValueError(f"TF {t} not measured")
        xt = X[:, gidx[t]]
        for j, g in enumerate(mod):
            w = Wlook.get((t, g), 0.0)
            D[:, j] += -w * xt
    return D, mod


def module_score(targets, module):
    D, mod = delta_matrix(targets, module)
    base = X[:, [gidx[g] for g in mod]].mean(axis=1)
    return base, base + D.mean(axis=1), D, mod


def alltf_screen(module):
    """Predicted module-level down-regulation for every single TF."""
    mod = [g for g in module if g in gidx]
    out = {}
    for t in tfs_expr:
        xt = X[:, gidx[t]].mean()
        out[t] = sum(-xt * Wlook.get((t, g), 0.0) for g in mod)   # negative = module down
    return pd.Series(out).sort_values()


def null_model(k, module, seed=0):
    """Null distribution of the per-cell module delta for a random TF subset of size k.
    Defined on the same scale as the observed value (mean over module genes)."""
    rng = np.random.default_rng(seed)
    mod = [g for g in module if g in gidx]
    base = {}
    for t in tfs_expr:
        base[t] = np.mean([-X[:, gidx[t]].mean() * Wlook.get((t, g), 0.0) for g in mod])
    vals = np.array([base[t] for t in tfs_expr])
    draws = rng.choice(vals, size=(N_NULL, k), replace=True).sum(axis=1)
    return draws


# ------------------------------------------------------------------ run
print("[2] running knockouts + null models ...")
gene_rows, mod_rows, null_rows = [], [], []
per_cell_store = {}
for mname, module in MODULES.items():
    for tname, tl in TARGETS.items():
        D, mod = delta_matrix(tl, module)
        base = X[:, [gidx[g] for g in mod]].mean(axis=1)
        delta_mod = D.mean(axis=1)                               # per-cell module delta
        for j, g in enumerate(mod):
            gene_rows.append({"module": mname, "target": tname, "gene": g,
                              "baseline_expr": X[:, gidx[g]].mean(),
                              "delta_log1p": D[:, j].mean(),
                              "delta_pct": D[:, j].mean() / X[:, gidx[g]].mean() * 100})
        mod_rows.append({"module": mname, "target": tname,
                         "module_baseline": base.mean(), "module_delta": delta_mod.mean(),
                         "module_delta_pct": delta_mod.mean() / base.mean() * 100,
                         "delta_OPLL": delta_mod[obs["group"].values == "OPLL"].mean(),
                         "delta_Control": delta_mod[obs["group"].values == "Control"].mean()})
        per_cell_store[(mname, tname)] = delta_mod
        # null model (matching subset size)
        draws = null_model(len(tl), module, seed=abs(hash((mname, tname))) % 2**31)
        obs_val = delta_mod.mean()
        z = (obs_val - draws.mean()) / draws.std(ddof=1)
        p = (1 + int((draws <= obs_val).sum())) / (1 + N_NULL)
        null_rows.append({"module": mname, "target": tname, "n_TF": len(tl),
                          "observed": obs_val, "null_mean": draws.mean(),
                          "null_sd": draws.std(ddof=1), "z": z, "emp_p": p})
        print(f"    {mname:12s} {tname:12s} module Δ={obs_val:+.4f}  z={z:+.2f}  p={p:.4f}")

gene_df = pd.DataFrame(gene_rows)
mod_df = pd.DataFrame(mod_rows)
null_df = pd.DataFrame(null_rows)
gene_df.to_csv(f"{TDIR}/EXT_gene_level_changes.csv", index=False)
mod_df.to_csv(f"{TDIR}/EXT_module_level_changes.csv", index=False)
null_df.to_csv(f"{TDIR}/EXT_null_model.csv", index=False)

# all-TF screens (for the null/ranking panel)
screen = pd.DataFrame({m: alltf_screen(mod) for m, mod in MODULES.items()})
screen.index.name = "TF"
screen.to_csv(f"{TDIR}/EXT_allTF_module_screen.csv")

# ------------------------------------------------------------------ figure
print("[3] plotting ...")
fig, axes = plt.subplots(2, 3, figsize=(13.6, 7.6))
fig.subplots_adjust(left=0.065, right=0.985, top=0.93, bottom=0.09, wspace=0.36, hspace=0.46)

# A. module-level delta across perturbations ------------------------------
ax = axes[0, 0]
tn = list(TARGETS)
mod_cols = {"ECM12": "#7F8C8D", "POSTN_module": "#B4436C"}
wbar = 0.38
for im, (mname, mm) in enumerate(mod_df.groupby("module", sort=False)):
    mm = mm.set_index("target").loc[tn]
    ax.barh(np.arange(len(tn)) + (im - 0.5) * wbar, mm["module_delta"] * 1000,
            height=wbar, color=mod_cols[mname], label=mname)
ax.set_yticks(np.arange(len(tn))); ax.set_yticklabels(tn)
ax.invert_yaxis(); ax.axvline(0, color="k", lw=0.7)
ax.set_xlabel("Module down-regulation ($\\times10^{-3}$, log1p)")
ax.set_title("A  Module response to knockouts", loc="left", fontweight="bold")
ax.legend(fontsize=7, frameon=False, loc="lower left")

# B. gene-level heatmap for the POSTN module -----------------------------
ax = axes[0, 1]
sub = gene_df[gene_df.module == "POSTN_module"].pivot(index="gene", columns="target", values="delta_pct")
sub = sub.loc[MODULES["POSTN_module"], tn]
vmax = np.nanmax(np.abs(sub.values))
im = ax.imshow(sub.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
ax.set_xticks(range(len(tn))); ax.set_xticklabels(tn, rotation=40, ha="right", fontsize=7)
ax.set_yticks(range(len(sub))); ax.set_yticklabels(sub.index, fontsize=7)
for i in range(sub.shape[0]):
    for j in range(sub.shape[1]):
        ax.text(j, i, f"{sub.values[i, j]:.1f}", ha="center", va="center", fontsize=6,
                color="white" if abs(sub.values[i, j]) > 0.6 * vmax else "#222")
ax.set_title("B  POSTN module, per-gene % change", loc="left", fontweight="bold")
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.set_label("% change", fontsize=7); cb.ax.tick_params(labelsize=6)

# C. all-TF screen vs null -----------------------------------------------
ax = axes[0, 2]
s = screen["POSTN_module"].sort_values()
colors = ["#C0392B" if t in ("HES1", "ID1", "HMGA1") else "#C7CED6" for t in s.index]
ax.bar(range(len(s)), s.values * 1000, color=colors, width=1.0)
for t in ("HES1", "ID1", "HMGA1"):
    if t in list(s.index):
        k = list(s.index).index(t)
        ax.annotate(t, (k, s.values[k] * 1000), textcoords="offset points", xytext=(0, 3),
                    ha="center", fontsize=7, color="#C0392B", fontweight="bold")
ax.axvline(0, color="k", lw=0.6)
ax.set_xlabel("TF (ranked, n=197)"); ax.set_ylabel("POSTN module Δ ($\\times10^{-3}$)")
ax.set_title("C  All-TF screen", loc="left", fontweight="bold")
ranks = {t: list(s.index).index(t) + 1 for t in ("HES1", "ID1", "HMGA1")}
ax.text(0.98, 0.06, "ranks  " + "  ".join(f"{t}={ranks[t]}" for t in ranks),
        transform=ax.transAxes, ha="right", fontsize=7, color="#C0392B")

# D. null-model z per perturbation ---------------------------------------
ax = axes[1, 0]
xpos = np.arange(len(tn)); wbar = 0.38
for im, (mname, mm) in enumerate(null_df.groupby("module", sort=False)):
    mm = mm.set_index("target").loc[tn]
    ax.bar(xpos + (im - 0.5) * wbar, mm["z"], width=wbar, color=mod_cols[mname], label=mname)
    for x, (z, p) in zip(xpos + (im - 0.5) * wbar, zip(mm["z"], mm["emp_p"])):
        ax.text(x, z + 0.15, f"p={p:.3f}", ha="center", fontsize=5.5, rotation=90, color="#444")
ax.axhline(0, color="k", lw=0.7)
ax.set_xticks(xpos); ax.set_xticklabels(tn, rotation=40, ha="right", fontsize=7)
ax.set_ylabel("Null-model z-score"); ax.set_title("D  Specificity vs random TFs", loc="left", fontweight="bold")
ax.legend(fontsize=7, frameon=False)

# E. per-cell POSTN module shift by group (strongest perturbation) -------
strong = null_df[null_df.module == "POSTN_module"].sort_values("z").iloc[0]["target"]
ax = axes[1, 1]
d = per_cell_store[("POSTN_module", strong)]
grp = obs["group"].values
for gp, cc in [("OPLL", C_OPLL), ("Control", C_CTRL)]:
    ax.hist(d[grp == gp] * 1000, bins=30, alpha=0.6, color=cc, label=f"{gp} (n={(grp==gp).sum()})")
ax.axvline(0, color="k", lw=0.7)
ax.set_xlabel("Per-cell POSTN module Δ ($\\times10^{-3}$)"); ax.set_ylabel("Cells")
ax.set_title(f"E  {strong} KO, per-cell shift", loc="left", fontweight="bold")
ax.legend(fontsize=7, frameon=False)

# F. UMAP of per-cell POSTN module delta ---------------------------------
ax = axes[1, 2]
u = a.obsm["X_umap"]
sc = ax.scatter(u[:, 0], u[:, 1], c=d * 1000, cmap="RdBu_r", s=16, edgecolor="none",
                vmin=-abs(d * 1000).max(), vmax=abs(d * 1000).max())
ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
ax.set_title(f"F  {strong} KO, atlas map", loc="left", fontweight="bold")
cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.03); cb.set_label("Δ ($\\times10^{-3}$)", fontsize=7); cb.ax.tick_params(labelsize=6)

fig.savefig(f"{FDIR}/VirtualKO_extended_6panel.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
src = Image.open(f"{FDIR}/VirtualKO_extended_6panel.png").convert("RGB")
src.save(f"{FDIR}/VirtualKO_extended_6panel.png", dpi=(300, 300))
src.save(f"{FDIR}/VirtualKO_extended_6panel.tif", dpi=(300, 300), compression="tiff_lzw")

# ------------------------------------------------------------------ report
rpt = {
    "modules": MODULES, "targets": list(TARGETS),
    "allTF_screen_ranks_POSTN_module": ranks,
    "module_level": mod_df.round(5).to_dict("records"),
    "null_model": null_df.round(4).to_dict("records"),
    "strongest_single_for_POSTN_module": strong,
}
with open(f"{OUT}/virtual_knockout_extended_summary.json", "w") as f:
    json.dump(rpt, f, indent=2, default=str)
print("\n=== module-level ===")
print(mod_df.round(4).to_string(index=False))
print("\n=== null model ===")
print(null_df.round(4).to_string(index=False))
print("\ndone ->", OUT)
