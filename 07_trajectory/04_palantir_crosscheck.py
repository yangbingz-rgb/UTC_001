#!/usr/bin/env python
"""Palantir cross-validation of the CD8 T differentiation axis (LACO N/C/LC).

Reads the exported CD8 subset (matrix.mtx + genes/cells + obs + harmony/umap),
runs Palantir diffusion maps -> multiscale space -> automatic terminal states,
then reports Palantir pseudotime and Tcf7 trajectory by group.
"""
import os, sys, json
import numpy as np, pandas as pd, scipy.io as sio, scipy.sparse as sp
import palantir, anndata as ad, scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = r"C:\Users\ZYB\biomn\data\laco_cd8_monocle3"
PIN = os.path.join(OUT, "palantir_in")
os.makedirs(os.path.join(OUT, "palantir_out"), exist_ok=True)
POUT = os.path.join(OUT, "palantir_out")
GROUPS = ["N", "C", "LC"]
GCOL = {"N": "#737373", "C": "#6BAED6", "LC": "#D1495B"}

def L(*a): print(pd.Timestamp.now().strftime("%H:%M:%S"), "-", *a, flush=True)

# ---- load ----
X = sio.mmread(os.path.join(PIN, "matrix.mtx")).tocsr()          # genes x cells
genes = [l.strip() for l in open(os.path.join(PIN, "genes.txt"))]
cells = [l.strip() for l in open(os.path.join(PIN, "cells.txt"))]
obs = pd.read_csv(os.path.join(PIN, "obs.csv"), index_col=0)
harmony = pd.read_csv(os.path.join(PIN, "harmony.csv"), index_col=0).loc[cells]
umap = pd.read_csv(os.path.join(PIN, "umap.csv"), index_col=0).loc[cells]
L("loaded", X.shape, "genes x cells;", "obs", obs.shape)

adata = ad.AnnData(X=X.T.tocsr())
adata.obs_names = cells
adata.var_names = genes
adata.obs = obs.copy()
adata.obsm["X_harmony"] = harmony.values
adata.obsm["X_umap"] = umap.values
adata.obs["group"] = pd.Categorical(adata.obs["group"], categories=GROUPS)

# ---- Palantir pipeline on harmony space ----
# run_diffusion_maps accepts AnnData; default pca_key='X_pca'. Put harmony in X_pca slot.
adata.obsm["X_pca"] = harmony.values.astype(np.float64)
L("running diffusion maps (knn=30, n_components=10) ...")
dm_res = palantir.utils.run_diffusion_maps(adata, n_components=10, knn=30, seed=1234)
L("determine_multiscale_space ...")
ms = palantir.utils.determine_multiscale_space(adata, n_eigs=None)
if ms is not None:
    adata.obsm["DM_EigenVectors_multiscaled"] = ms.values
L("multiscale space:", adata.obsm["DM_EigenVectors_multiscaled"].shape)

# ---- early cell: pick a Tpex (Tcf7-high, naive/progenitor) cell ----
# anchor on the cluster with highest mean Tcf7 (cluster 4) using the marker table
tcf7 = np.asarray(adata[:, "Tcf7"].X.todense()).ravel()
clu = adata.obs["cluster"].astype(str).values
clu_tcf7 = pd.Series(tcf7).groupby(clu).mean().sort_values(ascending=False)
L("mean Tcf7 by cluster:\n" + clu_tcf7.round(3).to_string())
early_cluster = clu_tcf7.index[0]
cand = np.where((clu == early_cluster) & (tcf7 > np.quantile(tcf7, 0.9)))[0]
# choose the candidate closest to its cluster centroid in harmony space
H = harmony.values
cen = H[cand].mean(0)
early_idx = cand[np.argmin(((H[cand] - cen) ** 2).sum(1))]
early_cell = cells[early_idx]
L("early cell:", early_cell, "cluster", early_cluster, "Tcf7", round(tcf7[early_idx], 3))

# ---- run palantir (auto terminal states) ----
L("run_palantir ...")
pr_res = palantir.core.run_palantir(adata, early_cell, num_waypoints=1200, seed=20,
                                    knn=30, n_jobs=-1)
pseudotime = adata.obs["palantir_pseudotime"]
L("pseudotime range:", round(pseudotime.min(), 3), "-", round(pseudotime.max(), 3))
fate_cols = [c for c in adata.obsm.get("palantir_fate_probabilities", pd.DataFrame()).columns] \
            if "palantir_fate_probabilities" in adata.obsm else []
L("fate probability columns:", fate_cols)
# terminal states
try:
    ts = adata.uns.get("palantir_fate_probabilities", {}).columns if "palantir_fate_probabilities" in adata.uns else None
except Exception:
    ts = None

# ---- Tcf7 by group across palantir pseudotime (binned means +/- 95% CI) ----
def binned(df, nb=40, q=0.995):
    pt = df["pt"].values; y = df["y"].values
    hi = np.quantile(pt, q); m = pt <= hi
    pt, y, g = pt[m], y[m], df["group"].values[m]
    edges = np.linspace(pt.min(), pt.max(), nb + 1)
    b = np.clip(np.digitize(pt, edges) - 1, 0, nb - 1)
    rows = []
    for gi in GROUPS:
        for k in range(nb):
            sel = (g == gi) & (b == k)
            if sel.sum() == 0: continue
            v = y[sel]
            se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
            rows.append(dict(group=gi, pt=pt[sel].mean(), m=v.mean(), lo=v.mean()-1.96*se,
                             hi=v.mean()+1.96*se, n=int(sel.sum())))
    return pd.DataFrame(rows)

df = pd.DataFrame(dict(pt=pseudotime.values, y=tcf7, group=adata.obs["group"].values))
# raw log-normalized
agg1 = binned(df)
agg1.to_csv(os.path.join(POUT, "palantir_Tcf7_binned_lognorm.csv"), index=False)
# z-scored (matches original figure's centered axis)
dfz = df.copy(); dfz["y"] = (dfz["y"] - dfz["y"].mean()) / dfz["y"].std()
agg2 = binned(dfz)
agg2.to_csv(os.path.join(POUT, "palantir_Tcf7_binned_z.csv"), index=False)

def curve_plot(agg, ylab, fn):
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    for gi in GROUPS:
        d = agg[agg.group == gi].sort_values("pt")
        ax.plot(d.pt, d.m, color=GCOL[gi], lw=1.6, label=gi)
        ax.fill_between(d.pt, d.lo, d.hi, color=GCOL[gi], alpha=0.18, lw=0)
    ax.set_title("Tcf7 (TCF-1) Trajectory Across Groups  [Palantir]")
    ax.set_xlabel("Palantir pseudotime"); ax.set_ylabel(ylab)
    ax.legend(title="Group", frameon=False)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.tight_layout(); fig.savefig(os.path.join(POUT, fn), dpi=300); plt.close(fig)

curve_plot(agg1, "Log-Normalized Expression", "FIG_palantir_Tcf7_lognorm.png")
curve_plot(agg2, "z-score", "FIG_palantir_Tcf7_z.png")

# ---- UMAP colored by palantir pseudotime ----
fig, ax = plt.subplots(figsize=(6.5, 5))
s = ax.scatter(umap.values[:, 0], umap.values[:, 1], c=pseudotime.values, s=1.2,
               cmap="viridis")
fig.colorbar(s, ax=ax, label="Palantir pseudotime")
ax.set_title("CD8 T | Palantir pseudotime"); ax.set_xticks([]); ax.set_yticks([])
fig.tight_layout(); fig.savefig(os.path.join(POUT, "umap_palantir_pseudotime.png"), dpi=300); plt.close(fig)

# ---- numbers ----
grp_mean = df.groupby("group")["y"].mean().reindex(GROUPS).round(3)
med_pt = df.groupby("group")["pt"].median().reindex(GROUPS).round(2)
summary = dict(n_cells=int(len(df)), early_cell=early_cell,
               tcf7_mean_by_group=grp_mean.to_dict(),
               median_pseudotime_by_group=med_pt.to_dict(),
               fate_columns=fate_cols,
               pt_range=[float(pseudotime.min()), float(pseudotime.max())])
json.dump(summary, open(os.path.join(POUT, "summary.json"), "w"), indent=2)

# per-cell pseudotime dump (for the comparison figure)
pc = pd.DataFrame(dict(cell=cells, group=adata.obs["group"].values,
                       Tcf7=tcf7, palantir_pt=pseudotime.values))
pc.to_csv(os.path.join(POUT, "palantir_pseudotime_per_cell.csv"), index=False)
print("\n== mean Tcf7 by group ==\n", grp_mean.to_string())
print("\n== median Palantir pseudotime by group ==\n", med_pt.to_string())
L("DONE palantir")
