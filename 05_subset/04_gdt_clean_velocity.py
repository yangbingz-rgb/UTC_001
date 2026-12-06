# -*- coding: utf-8 -*-
"""Re-run gdT velocity streamlines after removing the Cd8a+ abT contamination (cl0),
giving a clean gdT17 conclusion."""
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
VEL = os.path.join(DATA, "laco_exp1_gdt_velocity.h5ad")
OUT = os.path.join(DATA, "velocity", "gdt_clean")

def main():
    # 1. get cl0 (contamination) assignment from base subclustering
    b = an.read_h5ad(BASE)
    g = b[b.obs["singler_simple"] == "gdT"].copy()
    g.obs["group"] = g.obs["group"].astype(str)
    p = g.copy()
    sc.pp.highly_variable_genes(p, n_top_genes=400, flavor="seurat")
    p = p[:, p.var["highly_variable"]].copy()
    sc.pp.scale(p, max_value=10)
    sc.tl.pca(p, n_comps=15, random_state=0)
    sc.pp.neighbors(p, n_neighbors=15, n_pcs=12, random_state=0)
    sc.tl.leiden(p, resolution=0.6, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    cl = pd.Series(p.obs["leiden"].astype(str).values, index=p.obs_names)
    contam = set(cl[cl == "0"].index)  # Cd8a+ abT, remove
    print("cl0 contamination (to remove):", len(contam), "of", g.n_obs)

    # 2. load gdt velocity h5ad, align cl0 by obs_names
    a = an.read_h5ad(VEL)
    print("vel h5ad:", a.shape, "obs_names overlap with base gdT:",
          len(set(a.obs_names) & set(g.obs_names)))
    a.obs["_cl0"] = [1 if (n in contam) else 0 for n in a.obs_names]
    clean = a[a.obs["_cl0"] == 0].copy()
    print("clean gdT17 cells:", clean.n_obs, "by group:", clean.obs["group"].value_counts().to_dict())

    # 3. recompute embedding + velocity graph on clean subset
    sc.pp.neighbors(clean, n_neighbors=15, n_pcs=30, random_state=0)
    sc.tl.umap(clean, random_state=0)
    scv.tl.velocity_graph(clean, n_jobs=1)
    fig, ax = plt.subplots(figsize=(8, 6))
    scv.pl.velocity_embedding_stream(clean, basis="umap", color="group", ax=ax, legend_loc="right",
                                     title="Clean gdT17 velocity (Cd8a+ abT removed)", show=False, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "gdt_clean_stream_by_group.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    # 4. clean velocity stats by group
    print("\nclean velocity by group:")
    print(clean.obs.groupby("group")[["velocity_confidence", "velocity_length", "cyt_score", "exh_score"]].mean().round(3).to_string())
    clean.write(os.path.join(OUT, "gdt_clean_velocity.h5ad"))
    print("\nSaved to", OUT)

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    main()
