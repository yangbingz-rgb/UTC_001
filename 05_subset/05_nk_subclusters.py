# -*- coding: utf-8 -*-
"""
Mechanistic deep-dive on NK (LACO_exp1), full mouse-gene space.
A) Full-data gene recheck (Ifng/Gzmb/Gzma/Gzmc/Ccl5/Nkg7/... by group).
B) NK internal unsupervised sub-clustering: separate 'granzyme-store (Gzmc, N-like)'
   vs 'type-1 effector (Ccl5/Gzma/CD39, LC-like)' + group enrichment.
C) Exhaustion-score component decomposition: prove LC 'exhaustion' is CD39/Entpd1-driven
   (not TIM-3/Havcr2) -> mature tissue-resident activation, not exhaustion.
Outputs figures + CSVs under data/velocity/nk_mechanism/subcluster/.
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
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sc.settings.n_jobs = 1
sc.settings.verbosity = 0
mpl.rcParams["figure.autolayout"] = False
plt.ioff()

DATA = r"C:\Users\ZYB\biomn\data"
BASE = os.path.join(DATA, "laco_exp1_velocity_base.h5ad")
OUT = os.path.join(DATA, "velocity", "nk_mechanism", "subcluster")
os.makedirs(OUT, exist_ok=True)

GENES = ["Gzmb", "Gzma", "Gzmc", "Prf1", "Klrg1", "Nkg7", "Ccl5", "Ccl4", "Cxcl9",
         "Tbx21", "Eomes", "Runx3", "Zeb2", "Stat1", "Ifng", "Havcr2", "Entpd1",
         "Cd101", "Pdcd1", "Tox", "Lag3", "Tigit", "Ctla4", "Bcl2", "Mcl1", "Birc3"]

def main():
    a = an.read_h5ad(BASE)
    nk = a[a.obs["singler_simple"] == "NK"].copy()
    print("NK subset:", nk.shape)
    grp = nk.obs["group"].values

    # ============ A) full-data gene recheck ============
    rows = []
    for g in GENES:
        if g not in nk.var_names:
            continue
        i = list(nk.var_names).index(g)
        x = np.asarray(nk.X[:, i].todense()).ravel()
        rec = {"gene": g,
               "N": x[grp == "N"].mean(), "C": x[grp == "C"].mean(), "LC": x[grp == "LC"].mean(),
               "LC_vs_N": (x[grp == "LC"].mean() + 0.1) / (x[grp == "N"].mean() + 0.1),
               "p_LCvsN": stats.mannwhitneyu(x[grp == "LC"], x[grp == "N"], alternative="two-sided").pvalue}
        rows.append(rec)
    G = pd.DataFrame(rows).sort_values("LC_vs_N", ascending=False)
    G.to_csv(os.path.join(OUT, "nk_full_gene_recheck.csv"), index=False)
    print("\n=== A) full-data gene recheck (mean log1p-CPM by group) ===")
    print(G[["gene", "N", "C", "LC", "LC_vs_N", "p_LCvsN"]].to_string(index=False))

    # ============ B) unsupervised sub-clustering ============
    nkX = nk.copy()
    # use log1p-CPM already; compute HVG on the NK subset
    sc.pp.highly_variable_genes(nkX, n_top_genes=500, flavor="seurat")
    nkX = nkX[:, nkX.var["highly_variable"]].copy()
    sc.pp.scale(nkX, max_value=10)
    sc.tl.pca(nkX, n_comps=15, random_state=0)
    sc.pp.neighbors(nkX, n_neighbors=20, n_pcs=12, random_state=0)
    sc.tl.umap(nkX, random_state=0)
    sc.tl.leiden(nkX, resolution=0.8, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    clust = nkX.obs["leiden"].astype(str)
    nk.obs["subcluster"] = pd.Categorical(clust.values)

    # annotate clusters by markers (mean of top markers)
    marker_means = {}
    for g in ["Gzmc", "Gzmb", "Prf1", "Ccl5", "Gzma", "Nkg7", "Tbx21", "Entpd1", "Havcr2"]:
        if g in nk.var_names:
            i = list(nk.var_names).index(g)
            marker_means[g] = np.asarray(nk.X[:, i].todense()).ravel()
    mk = pd.DataFrame({k: v for k, v in marker_means.items()})
    mk["subcluster"] = clust.values
    mksum = mk.groupby("subcluster").mean()
    print("\n=== B) cluster marker means ===")
    print(mksum.round(2).to_string())

    # cross-tab cluster vs group
    ct = pd.crosstab(clust, nk.obs["group"])
    print("\n=== B) cluster x group ===")
    print(ct.to_string())

    # ============ figures ============
    # UMAP colored by subcluster
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    cmap = plt.get_cmap("tab10")
    cats = sorted(set(clust))
    for ax, col, title in [(axes[0], "subcluster", "NK sub-clusters (unsupervised)"),
                           (axes[1], "group", "by arm")]:
        for c in cats:
            sel = (nkX.obs["leiden"].astype(str) == c) if col == "subcluster" else None
        # group coloring on nx
        if col == "subcluster":
            for c in cats:
                sel = (nkX.obs["leiden"].astype(str) == c)
                axes[0].scatter(nkX.obsm["X_umap"][sel, 0], nkX.obsm["X_umap"][sel, 1],
                                s=14, c=[cmap(int(c))], label=c, alpha=0.8)
            axes[0].set_title(title); axes[0].legend(fontsize=8, frameon=False)
        else:
            gcol = {"N": "#6baed6", "C": "#9e9ac8", "LC": "#d62728"}
            for gg in ["N", "C", "LC"]:
                sel = nk.obs["group"].values == gg
                axes[1].scatter(nkX.obsm["X_umap"][sel, 0], nkX.obsm["X_umap"][sel, 1],
                                s=14, c=gcol[gg], label=gg, alpha=0.8)
            axes[1].set_title(title); axes[1].legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "nk_subcluster_umap.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    # composition stacked bar by cluster within each group
    frac = ct.div(ct.sum(axis=1), axis=0).T  # group x cluster frac
    fig, ax = plt.subplots(figsize=(7, 5))
    bottom = np.zeros(len(frac.index))
    from matplotlib import cm
    for ci, c in enumerate(cats):
        vals = frac[c].reindex(["N", "C", "LC"]).values
        ax.bar(frac.index, vals, bottom=bottom, label="cl%s" % c, color=cmap(ci), width=0.6)
        bottom += vals
    ax.set_ylabel("fraction of cells"); ax.set_xlabel("group")
    ax.set_title("NK sub-cluster composition by arm")
    ax.legend(fontsize=8, frameon=False, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "nk_subcluster_by_group.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    # B) save subcluster info
    nk.obs[["group", "subcluster"]].to_csv(
        os.path.join(OUT, "nk_subcluster_obs.csv"))
    mksum.to_csv(os.path.join(OUT, "nk_subcluster_markers.csv"))

    # ============ C) exhaustion component decomposition ============
    exh_genes = [g for g in ["Pdcd1", "Tox", "Havcr2", "Lag3", "Entpd1", "Cd101", "Tigit", "Ctla4"] if g in nk.var_names]
    print("\n=== C) exhaustion gene-set present:", exh_genes)
    comp = []
    for g in exh_genes:
        i = list(nk.var_names).index(g)
        x = np.asarray(nk.X[:, i].todense()).ravel()
        comp.append({"gene": g, "N": x[grp == "N"].mean(), "LC": x[grp == "LC"].mean(),
                     "diff_LC_minus_N": x[grp == "LC"].mean() - x[grp == "N"].mean()})
    comp = pd.DataFrame(comp).sort_values("diff_LC_minus_N", ascending=False)
    comp.to_csv(os.path.join(OUT, "nk_exhaustion_decompose.csv"), index=False)
    print(comp.to_string(index=False))

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.barh(comp["gene"], comp["diff_LC_minus_N"],
            color=["#d62728" if v > 0 else "#1f77b4" for v in comp["diff_LC_minus_N"]])
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("LC - N (mean log1p-CPM)")
    ax.set_title("Exhaustion-score component breakdown (LC vs N)\nCD39/Entpd1 drives 'exhaustion'; TIM-3/Havcr2 is DOWN")
    ax.invert_yaxis()
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "nk_exhaustion_decompose.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    # CD39 vs TIM-3 by group (bar)
    fig, ax = plt.subplots(figsize=(6, 4.2))
    gcol = {"N": "#6baed6", "C": "#9e9ac8", "LC": "#d62728"}
    for k, gene in enumerate(["Entpd1", "Havcr2"]):
        i = list(nk.var_names).index(gene)
        x = np.asarray(nk.X[:, i].todense()).ravel()
        means = [x[grp == gg].mean() for gg in ["N", "C", "LC"]]
        ax.bar(np.arange(3) + k * 0.35, means, 0.33, label=gene, color=gcol.values() if k == 0 else None)
    # simpler: grouped
    ax.legend(["Entpd1 (CD39)", "Havcr2 (TIM-3)"], fontsize=8, frameon=False)
    ax.set_xticks([0.17, 1.17, 2.17]); ax.set_xticklabels(["N", "C", "LC"])
    ax.set_ylabel("mean log1p-CPM"); ax.set_title("CD39 (Entpd1) UP, TIM-3 (Havcr2) DOWN in LC")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "nk_cd39_tim3.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    print("\nSaved outputs to", OUT)

if __name__ == "__main__":
    main()
