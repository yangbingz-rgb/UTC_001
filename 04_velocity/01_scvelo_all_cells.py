# -*- coding: utf-8 -*-
"""
scVelo RNA velocity on LACO_exp1 (mouse, 37095 cells).
Full run: filter_and_normalize -> moments -> velocity(deterministic) -> velocity_graph -> stream embedding.
Saves velocity results + stream plot colored by cell_type_final.
"""
import scvelo as scv
import scanpy as sc
import anndata as ad
import os, time

DATA = r"C:\Users\ZYB\biomn\data"
OUT = os.path.join(DATA, "velocity")

def main():
    t0 = time.time()
    def log(m): print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)

    scv.settings.verbosity = 3
    scv.settings.n_jobs = 1   # avoid multiprocessing spawn re-exec on Windows

    log("load velocity base")
    adata = ad.read_h5ad(os.path.join(DATA, "laco_exp1_velocity_base.h5ad"))
    log(f"shape {adata.shape}; layers {list(adata.layers.keys())}")
    log(f"spliced nnz={adata.layers['spliced'].nnz} unspliced nnz={adata.layers['unspliced'].nnz}")

    scv.pp.filter_and_normalize(adata, min_shared_counts=20)
    log(f"after filter_and_normalize: {adata.shape}")

    sc.pp.highly_variable_genes(adata, n_top_genes=2500, flavor="seurat")
    log(f"HVG selected: {int(adata.var['highly_variable'].sum())}")

    scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
    log("moments done")

    scv.tl.velocity(adata, mode="deterministic")
    log("velocity done")

    scv.tl.velocity_graph(adata)
    log("velocity_graph done")

    # checkpoint save (slow steps done)
    adata.write_h5ad(os.path.join(DATA, "laco_exp1_velocity.h5ad"))
    log("checkpoint saved laco_exp1_velocity.h5ad")

    scv.tl.velocity_embedding(adata, basis="umap")
    log("velocity_embedding done")

    scv.tl.velocity_confidence(adata)
    log("confidence done")

    out_h5 = os.path.join(DATA, "laco_exp1_velocity.h5ad")
    adata.write_h5ad(out_h5)
    log(f"saved {out_h5}")

    # ---- plots ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(OUT, exist_ok=True)

    fig, ax = plt.subplots(figsize=(8, 7))
    scv.pl.velocity_embedding_stream(adata, basis="umap", color="cell_type_final", ax=ax,
                                     legend_loc="right margin", title="LACO_exp1 RNA velocity", show=False)
    fig.tight_layout()
    p = os.path.join(OUT, "velocity_stream_full.png")
    fig.savefig(p, dpi=150, bbox_inches="tight")
    log(f"saved plot {p}")
    plt.close(fig)

    log("DONE")

if __name__ == "__main__":
    main()
