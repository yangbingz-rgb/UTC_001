# -*- coding: utf-8 -*-
"""
Stage 2: Monocyte -> mature TAM 子集 scVelo velocity。
Windows 需 __main__ 守卫（scvelo parallelize 用 multiprocessing）。
"""
import os, time, numpy as np, pandas as pd
import anndata as ad
import scvelo as scv
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = r"C:\Users\ZYB\biomn\data"
OUT  = os.path.join(DATA, "velocity")
t0 = time.time()
def log(m): print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)

def main():
    scv.settings.verbosity = 0
    scv.settings.n_jobs = 1
    sc.settings.n_jobs = 1

    log("load subset")
    a = ad.read_h5ad(os.path.join(OUT, "myeloid_subset.h5ad"))
    log(f"shape {a.shape}; layers {list(a.layers.keys())}")
    a.obs["myeloid_subtype_plot"] = a.obs["myeloid_subtype"].astype(str).replace("nan","Mac_unlabeled")

    log("scv.tl.velocity (deterministic)")
    scv.tl.velocity(a, mode="deterministic")
    log("scv.tl.velocity_graph")
    scv.tl.velocity_graph(a)
    log("scv.tl.velocity_embedding (umap)")
    scv.tl.velocity_embedding(a, basis="umap")

    a.write_h5ad(os.path.join(OUT, "myeloid_subset_vel.h5ad"))
    log("saved myeloid_subset_vel.h5ad")

    col = "myeloid_subtype_plot"
    fig, axes = plt.subplots(1, 2, figsize=(18, 7))
    scv.pl.velocity_embedding_stream(a, basis="umap", color=col, ax=axes[0], show=False,
                                     legend_loc="right margin", title="Velocity stream (subtype)", legend_fontsize=7)
    scv.pl.velocity_embedding_stream(a, basis="umap", color="group", ax=axes[1], show=False,
                                     legend_loc="right margin", title="Velocity stream (group)", legend_fontsize=7)
    for ax in axes: ax.set_xlabel(""); ax.set_ylabel("")
    fig.tight_layout()
    p = os.path.join(OUT, "myeloid_velocity_stream.png")
    fig.savefig(p, dpi=150, bbox_inches="tight")
    log(f"saved {p}")

    scv.tl.velocity_confidence(a)
    print("\n=== velocity_confidence by subtype (mean) ===")
    print(a.obs.groupby("myeloid_subtype_plot", observed=True)["velocity_confidence"].mean().round(3).to_string())
    log("STAGE2 DONE")

if __name__ == "__main__":
    main()
