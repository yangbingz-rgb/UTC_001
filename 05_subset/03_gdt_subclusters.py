# -*- coding: utf-8 -*-
"""Characterise the two gdT populations (LC 'island' vs N/C 'top-left').
Sub-cluster gdT on full mouse genes, cross-tab with group, marker/DEG profiling,
and functional interpretation (IL-17 gdT17 vs type-1/cytotoxic vs naive/memory vs exhausted).
"""
import os, sys
import numpy as np
import pandas as pd
import anndata as an
import scanpy as sc
from scipy import stats
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sc.settings.n_jobs = 1
sc.settings.verbosity = 0
mpl.rcParams["figure.autolayout"] = False
plt.ioff()

DATA = r"C:\Users\ZYB\biomn\data"
BASE = os.path.join(DATA, "laco_exp1_velocity_base.h5ad")
OUT = os.path.join(DATA, "velocity", "gdt")
os.makedirs(OUT, exist_ok=True)

MARK = ["Trdc", "Cd3e", "Cd8a", "Cd4", "Ifng", "Il17a", "Il22", "Tbx21", "Eomes",
        "Gzma", "Gzmb", "Prf1", "Klrk1", "Klrg1", "Nkg7", "Ccl5", "Cxcl10",
        "Havcr2", "Lag3", "Pdcd1", "Ctla4", "Tigit", "Cd27", "Ccr7", "Sell",
        "Klrk1", "Mki67", "Il2rb", "Il18r1", "Trdv1", "Trdv4", "Trgv2", "Rorc"]

def main():
    a = an.read_h5ad(BASE)
    g = a[a.obs["singler_simple"] == "gdT"].copy()
    g.obs["group"] = g.obs["group"].astype(str)
    print("gdT subset:", g.shape)
    p = g.copy()
    sc.pp.highly_variable_genes(p, n_top_genes=400, flavor="seurat")
    p = p[:, p.var["highly_variable"]].copy()
    sc.pp.scale(p, max_value=10)
    sc.tl.pca(p, n_comps=15, random_state=0)
    sc.pp.neighbors(p, n_neighbors=15, n_pcs=12, random_state=0)
    sc.tl.umap(p, random_state=0)
    sc.tl.leiden(p, resolution=0.6, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    cl = p.obs["leiden"].astype(str).values
    grp = g.obs["group"].values
    um = p.obsm["X_umap"]

    print("\ncluster x group:")
    ct = pd.crosstab(cl, grp)
    print(ct.to_string())

    def gex(gene):
        if gene not in g.var_names:
            return None
        i = list(g.var_names).index(gene)
        return np.asarray(g.X[:, i].todense()).ravel()

    rows = []
    for gene in MARK:
        x = gex(gene)
        if x is None:
            continue
        rec = {"gene": gene}
        for c in sorted(set(cl)):
            rec["cl%s" % c] = x[cl == c].mean()
        rows.append(rec)
    T = pd.DataFrame(rows).set_index("gene")
    T.to_csv(os.path.join(OUT, "gdt_marker_by_subcluster.csv"))
    pd.set_option("display.width", 200)
    print("\nmarker means by subcluster:")
    print(T.round(2).to_string())

    # label clusters by dominant feature
    def label(c):
        s = T["cl" + c]
        tdc = s.get("Trdc", 1); cda = s.get("Cd8a", 0); il = s.get("Il17a", 0)
        cx = s.get("Cxcl10", 0); pdc = s.get("Pdcd1", 0); nk = s.get("Nkg7", 0)
        if tdc < 0.5 or cda > 0.5:
            return "Cd8a+ abT (contamination)"
        if il > 0.9 and cx > 0.9:
            return "IL17+/CXCL10/PD1 gdT17 (LC)"
        if il > 0.9:
            return "IL17+ gdT17 (N/C)"
        return "gdT17 (transitional)"
    print("\ncluster identities:")
    for c in sorted(set(cl)):
        print("cl%s: %s  (n=%d)" % (c, label(c), (cl == c).sum()))

    # figure: UMAP by subcluster (labeled) and by group
    pal = plt.get_cmap("tab10")
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    for c in sorted(set(cl)):
        sel = cl == c
        axes[0].scatter(um[sel, 0], um[sel, 1], s=16, color=pal(int(c)), alpha=0.85)
        cx, cy = um[sel, 0].mean(), um[sel, 1].mean()
        axes[0].annotate("cl%s\n%s" % (c, label(c)), (cx, cy), fontsize=8, ha="center", va="center",
                         color="white", bbox=dict(boxstyle="round,pad=0.2", fc=pal(int(c)), ec="black", lw=0.6))
    axes[0].set_title("gdT sub-clusters"); axes[0].set_xlabel("UMAP-1"); axes[0].set_ylabel("UMAP-2")
    gcol = {"N": "#6baed6", "C": "#9e9ac8", "LC": "#d62728"}
    for gg in ["N", "C", "LC"]:
        sel = grp == gg
        axes[1].scatter(um[sel, 0], um[sel, 1], s=16, color=gcol[gg], alpha=0.85, label=gg)
    axes[1].set_title("gdT by arm"); axes[1].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "gdt_subcluster_umap.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    # composition stacked bar
    frac = ct.div(ct.sum(axis=1), axis=0).T
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    bottom = np.zeros(len(frac.index))
    for ci, c in enumerate(sorted(set(cl))):
        vals = frac[c].reindex(["N", "C", "LC"]).values
        ax.bar(frac.index, vals, bottom=bottom, label="cl%s" % c, color=pal(ci), width=0.6)
        bottom += vals
    ax.set_ylabel("fraction"); ax.set_xlabel("group"); ax.set_title("gdT sub-cluster composition by arm")
    ax.legend(fontsize=7, frameon=False, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "gdt_subcluster_by_group.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    print("\nSaved to", OUT)

if __name__ == "__main__":
    main()
