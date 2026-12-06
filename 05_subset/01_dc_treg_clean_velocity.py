# -*- coding: utf-8 -*-
"""CLEAN RNA velocity for mouse DC and Treg: remove cross-lineage contaminants first,
then run scVelo deterministic velocity + group-gene summary + stream.
(Contamination: DC -> macrophage (C1qa/Cd68/Adgre1) + lymphoid (Cd3e/Cd8a/Trdc);
 Treg -> CD8 T (Cd8a) + Foxp3-negative non-Treg.)"""
import os, sys, warnings
import numpy as np
import pandas as pd
import anndata as an
import scanpy as sc
import scvelo as scv
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
scv.settings.verbosity = 0
scv.settings.n_jobs = 1
sc.settings.n_jobs = 1
plt.ioff()

DATA = r"C:\Users\ZYB\biomn\data"
BASE = os.path.join(DATA, "laco_exp1_velocity_base.h5ad")
OUT = os.path.join(DATA, "velocity", "dc_treg_clean")
os.makedirs(OUT, exist_ok=True)
GENES = {
    "DC": ["H2-Aa", "Cd74", "Flt3", "Zbtb46", "Xcr1", "Batf3", "Clec9a", "Itgax", "Siglech", "Bst2",
           "Ccr7", "Ccl22", "Il12b", "Il6", "Tnf", "Cd40", "Cd80", "Cd86", "Il1b", "Cxcl10", "Mki67", "Lamp3", "Cd14"],
    "Treg": ["Foxp3", "Il2ra", "Ctla4", "Icos", "Entpd1", "Il10", "Ccr7", "Sell", "Il7r", "Tbx21", "Ifng",
             "Gzmb", "Stat1", "Mki67", "Cd44", "Pdcd1", "Tnfrsf18", "Lag3"],
}

def col(mat, i):
    x = mat[:, i]
    if hasattr(x, "toarray"):
        x = x.toarray()
    return np.asarray(x).ravel()

def gex(ad, gene):
    if gene not in ad.var_names:
        return None
    i = list(ad.var_names).index(gene)
    return col(ad.X, i)

def run(lin):
    print("\n" + "=" * 72)
    print("CLEAN VELOCITY:", lin)
    a = an.read_h5ad(BASE)
    sub = a[a.obs["singler_simple"] == lin].copy()
    sub.obs["group"] = sub.obs["group"].astype(str)
    n0 = sub.n_obs
    print("cells:", n0, sub.obs["group"].value_counts().to_dict())

    # ---- contamination mask ----
    if lin == "DC":
        c1qa = gex(sub, "C1qa"); adgre = gex(sub, "Adgre1"); cd68 = gex(sub, "Cd68")
        cd3e = gex(sub, "Cd3e"); cd8a = gex(sub, "Cd8a"); trdc = gex(sub, "Trdc")
        mask = np.zeros(sub.n_obs, bool)
        if c1qa is not None and adgre is not None:
            mask |= (c1qa > 1.5) & (adgre > 0.3)   # strong macrophage
        if cd68 is not None:
            mask |= (cd68 > 2.0) & (c1qa > 1.0)
        for arr in [cd3e, cd8a, trdc]:
            if arr is not None:
                mask |= (arr > 1.0)
        print("  macrophage/lymphoid contaminants removed: %d (%.1f%%)" % (mask.sum(), 100 * mask.mean()))
    else:  # Treg
        cd8a = gex(sub, "Cd8a"); foxp3 = gex(sub, "Foxp3"); cd4 = gex(sub, "Cd4")
        mask = np.zeros(sub.n_obs, bool)
        if cd8a is not None:
            mask |= (cd8a > 1.0)                    # CD8 T contamination
        if foxp3 is not None and cd4 is not None:
            mask |= (foxp3 < 0.05) & (cd4 < 0.1)    # non-Treg contaminant
        print("  CD8 T + non-Treg contaminants removed: %d (%.1f%%)" % (mask.sum(), 100 * mask.mean()))

    sub = sub[~mask].copy()
    print("clean cells:", sub.n_obs, sub.obs["group"].value_counts().to_dict())

    # ---- scVelo pipeline ----
    scv.pp.filter_and_normalize(sub, min_shared_counts=20)
    sc.pp.highly_variable_genes(sub, n_top_genes=800, flavor="seurat")
    sub = sub[:, sub.var["highly_variable"]].copy()
    sc.tl.pca(sub, n_comps=25, random_state=0)
    sc.pp.neighbors(sub, n_neighbors=20, n_pcs=25, random_state=0)
    scv.pp.moments(sub, n_pcs=25, n_neighbors=20)
    scv.tl.velocity(sub, mode="deterministic")
    scv.tl.velocity_graph(sub, n_jobs=1)
    scv.tl.velocity_confidence(sub)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    gcol = {"N": "#6baed6", "C": "#9e9ac8", "LC": "#d62728"}
    scv.pl.velocity_embedding_stream(sub, basis="umap", color="group", ax=axes[0], legend_loc="none",
                                     title="%s clean velocity (n=%d)" % (lin, sub.n_obs), show=False, frameon=False)
    axes[0].legend(handles=[plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=gcol[g], markersize=8, label=g)
                            for g in ["N", "C", "LC"]], frameon=False, fontsize=8)
    sc.pl.umap(sub, color="velocity_confidence", ax=axes[1], cmap="viridis", legend_loc="right",
               title="velocity-confidence", show=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "%s_clean_velocity_stream.png" % lin), dpi=200, bbox_inches="tight")
    plt.close(fig)

    print("\ngroup summary:") 
    print(sub.obs.groupby("group")[["velocity_confidence", "velocity_length"]].mean().round(3).to_string())
    rows = []
    for g in GENES[lin]:
        x = gex(sub, g)
        if x is None:
            continue
        rows.append({"gene": g, "N": x[sub.obs["group"] == "N"].mean(),
                     "C": x[sub.obs["group"] == "C"].mean(), "LC": x[sub.obs["group"] == "LC"].mean()})
    G = pd.DataFrame(rows).set_index("gene")
    G.to_csv(os.path.join(OUT, "%s_clean_group_genes.csv" % lin))
    print("\nkey genes (clean log1p-CPM by group):")
    print(G.round(2).to_string())
    sub.write(os.path.join(OUT, "%s_clean_velocity.h5ad" % lin))
    print("saved", lin)

if __name__ == "__main__":
    for lin in ["DC", "Treg"]:
        run(lin)
