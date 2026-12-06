# -*- coding: utf-8 -*-
"""
Extended Data Fig. 5 -- panels c and d (Python / scVelo)

c : DC RNA-velocity streamlines (coloured by group) + per-cell velocity confidence
    source: biomn/data/velocity/dc_treg_clean/DC_clean_velocity.h5ad (4,528 cells)
d : gdT UMAP coloured by leiden cluster and by treatment arm
    source: biomn/data/velocity/gdt_clean/gdt_clean_velocity.h5ad (207 cells)

Rendered at the exact size used in the assembled figure, 8.5 pt base font.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_TMP = os.path.join(HERE, "_cache")
os.makedirs(_TMP, exist_ok=True)
for _v in ("MPLCONFIGDIR", "NUMBA_CACHE_DIR", "TMP", "TEMP"):
    os.environ[_v] = _TMP

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import anndata as an
import scvelo as scv

# single-threaded neighbour search (sandbox: no named pipes)
import scvelo.plotting.velocity_embedding_grid as _vgrid
import sklearn.neighbors._base as _skbase
import joblib
from sklearn.neighbors import NearestNeighbors as _SkNN


class _NN1(_SkNN):
    def __init__(self, *a, **k):
        k["n_jobs"] = 1
        super().__init__(*a, **k)


_vgrid.NearestNeighbors = _NN1
_orig_par = _skbase.Parallel
_skbase.Parallel = lambda n_jobs=None, *a, **k: _orig_par(n_jobs=1)
_SEQ = joblib.parallel_backend("sequential")

sys.stdout.reconfigure(encoding="utf-8")
scv.settings.verbosity = 0
scv.settings.n_jobs = 1

BASE = 9.8
mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": BASE, "axes.titlesize": BASE,
    "axes.labelsize": BASE, "legend.fontsize": BASE - 1.6,
    "savefig.dpi": 600, "figure.facecolor": "white",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

DATA = r"C:\Users\ZYB\biomn\data"
OUT = os.path.join(HERE, "panels")
os.makedirs(OUT, exist_ok=True)
GCOL = {"N": "#4C72B0", "C": "#DD8452", "LC": "#55A868"}


def bare(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.4)


def save(fig, name):
    for ax in fig.axes:
        for c in ax.collections:
            try:
                c.set_rasterized(True)
            except Exception:
                pass
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, name + "." + ext), dpi=600, facecolor="white")
    plt.close(fig)
    print("  wrote", name)


# ================================================================= panel c
print("panel c: DC velocity")
dc = an.read_h5ad(os.path.join(DATA, "velocity", "dc_treg_clean", "DC_clean_velocity.h5ad"))
print("  cells:", dc.n_obs, " groups:", dc.obs["group"].value_counts().to_dict())

WC, HC = 4.40, 2.40
fig, axes = plt.subplots(1, 2, figsize=(WC, HC))

ax = axes[0]
with _SEQ:
    scv.pl.velocity_embedding_stream(
        dc, basis="umap", color="group", ax=ax,
        palette=[GCOL[g] for g in ["N", "C", "LC"]],
        legend_loc="right margin", title="", show=False, frameon=False,
        size=18, alpha=0.55, arrow_size=0.5, linewidth=0.4, density=1.2,
        legend_fontsize=BASE - 1.6)
ax.set_title("DC RNA velocity (n=%d)" % dc.n_obs, fontsize=BASE - 0.3, fontweight="bold", pad=3)
# explicit group legend (scVelo's right-margin legend is clipped by the tight layout)
from matplotlib.lines import Line2D
_h = [Line2D([0], [0], marker="o", linestyle="", markersize=5.5,
             markerfacecolor=GCOL[g], markeredgecolor="none", label=g) for g in ["N", "C", "LC"]]
ax.legend(handles=_h, loc="lower left", frameon=False, fontsize=BASE - 1.8,
          handletextpad=0.3, labelspacing=0.25, borderaxespad=0.2, title=None)
bare(ax)

ax = axes[1]
xy = dc.obsm["X_umap"]
conf = np.asarray(dc.obs["velocity_confidence"], dtype=float)
order = np.argsort(conf)
sc_ = ax.scatter(xy[order, 0], xy[order, 1], c=conf[order], s=4, cmap="viridis",
                 linewidths=0, alpha=0.95, vmin=np.nanmin(conf), vmax=np.nanmax(conf))
cb = fig.colorbar(sc_, ax=ax, fraction=0.045, pad=0.02)
cb.set_label("velocity confidence", fontsize=BASE - 1.5)
cb.ax.tick_params(labelsize=BASE - 2.5)
ax.set_title("velocity confidence", fontsize=BASE - 0.3, fontweight="bold", pad=3)
bare(ax)

fig.subplots_adjust(left=0.005, right=0.985, top=0.90, bottom=0.02, wspace=0.06)
save(fig, "c_dc_velocity")

# ================================================================= panel d
print("panel d: gdT")
gd = an.read_h5ad(os.path.join(DATA, "velocity", "gdt_clean", "gdt_clean_velocity.h5ad"))
print("  cells:", gd.n_obs, " groups:", gd.obs["group"].value_counts().to_dict())
cl = gd.obs["leiden"].astype(str).values
print("  leiden sizes:", pd.Series(cl).value_counts().to_dict())

WD, HD = 2.60, 2.40
fig, axes = plt.subplots(1, 2, figsize=(WD, HD))
xy = gd.obsm["X_umap"]
lev = sorted(set(cl), key=lambda z: (len(z), z))
pal = dict(zip(lev, mpl.cm.tab20(np.linspace(0, 1, len(lev)))))
for k in lev:
    m = cl == k
    axes[0].scatter(xy[m, 0], xy[m, 1], s=9, color=pal[k], linewidths=0,
                    alpha=0.9, label="c%s (n=%d)" % (k, m.sum()))
axes[0].legend(loc="best", fontsize=BASE - 2.2, frameon=False, handletextpad=0.2,
               labelspacing=0.25)
axes[0].set_title("gdT clusters (leiden)", fontsize=BASE - 0.6, fontweight="bold", pad=3)
bare(axes[0])

grp = gd.obs["group"].astype(str).values
for g in ["N", "C", "LC"]:
    m = grp == g
    axes[1].scatter(xy[m, 0], xy[m, 1], s=9, color=GCOL[g], linewidths=0,
                    alpha=0.9, label="%s (n=%d)" % (g, m.sum()))
axes[1].legend(loc="best", fontsize=BASE - 2.2, frameon=False, handletextpad=0.2,
               labelspacing=0.25)
axes[1].set_title("gdT by arm", fontsize=BASE - 0.6, fontweight="bold", pad=3)
bare(axes[1])

fig.subplots_adjust(left=0.005, right=0.995, top=0.90, bottom=0.02, wspace=0.08)
save(fig, "d_gdt")

print("done")
