# -*- coding: utf-8 -*-
"""CD8 T-subset RNA velocity + Tpex->Tex state classification for LACO_exp1."""
import scvelo as scv
import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd
import os, time

DATA = r"C:\Users\ZYB\biomn\data"
OUT = os.path.join(DATA, "velocity")
os.makedirs(OUT, exist_ok=True)

# state marker panel (mouse genes, log1p-CPM X of velocity_base)
EXH = ["Tcf7","Sell","Il7r","Slamf6","Ccr7","Cxcr5","Lef1",
       "Pdcd1","Tox","Havcr2","Lag3","Entpd1","Cd101","Tigit","Ctla4",
       "Gzmb","Gzmk","Prf1","Ifng","Klrg1","Cx3cr1","Nkg7","Ccl5",
       "Cd38","Icos","Cd69","Mki67","Top2a"]

def classify_states(ad):
    X = ad.X.tocsr() if hasattr(ad.X, "tocsr") else ad.X
    gi = {g: i for i, g in enumerate(ad.var_names)}
    def col(g):
        return np.asarray(X[:, gi[g]].toarray()).ravel() if g in gi else np.zeros(ad.n_obs)
    Tcf7=col("Tcf7"); Sell=col("Sell"); Pdcd1=col("Pdcd1")
    Havcr2=col("Havcr2"); Entpd1=col("Entpd1"); Cd101=col("Cd101")
    Cx3cr1=col("Cx3cr1"); Klrg1=col("Klrg1"); Tox=col("Tox")
    lab = np.full(ad.n_obs, "", dtype=object)
    is_tpex  = (Tcf7>0.5) & (Pdcd1>0.5)
    is_naive = (Tcf7>0.5) & (Sell>0.5) & (Pdcd1<=0.5)
    is_tex   = (Tcf7<=0.5) & ((Havcr2>0.5)|(Entpd1>0.5)|(Cd101>0.5))
    is_eff   = (Tcf7<=0.5) & ((Cx3cr1>0.5)|(Klrg1>0.5)) & ~is_tex
    lab[is_tpex]="Tpex"; lab[is_naive]="Naive"; lab[is_tex]="Tex"; lab[is_eff]="Effector"
    lab[lab==""]="Other"
    ad.obs["state"]=lab
    ad.obs["Tcf7"]=Tcf7; ad.obs["Pdcd1"]=Pdcd1; ad.obs["Havcr2"]=Havcr2; ad.obs["Tox"]=Tox

def main():
    t0=time.time()
    def log(m): print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)
    scv.settings.verbosity=3; scv.settings.n_jobs=1

    log("load velocity base")
    adata = ad.read_h5ad(os.path.join(DATA,"laco_exp1_velocity_base.h5ad"))
    cd8 = adata[adata.obs["singler_simple"].astype(str).values == "CD8 T"].copy()
    log(f"CD8 T subset: {cd8.shape}  state counts will be computed")
    log("group counts: " + str(cd8.obs["group"].value_counts().to_dict()))

    # classify states BEFORE scv overwrites X
    classify_states(cd8)
    log("state counts: " + str(cd8.obs["state"].value_counts().to_dict()))
    # state x group
    ct = pd.crosstab(cd8.obs["group"], cd8.obs["state"])
    print(ct.to_string())

    # velocity pipeline on subset
    scv.pp.filter_and_normalize(cd8, min_shared_counts=20)
    sc.pp.highly_variable_genes(cd8, n_top_genes=1500, flavor="seurat")
    log(f"after filter/norm: {cd8.shape}, HVG={int(cd8.var['highly_variable'].sum())}")
    scv.pp.moments(cd8, n_pcs=30, n_neighbors=30)
    log("moments done")
    sc.tl.umap(cd8)   # CD8-specific UMAP
    log("umap done")
    scv.tl.velocity(cd8, mode="deterministic")
    scv.tl.velocity_graph(cd8)
    log("velocity+graph done")
    scv.tl.velocity_embedding(cd8, basis="umap")
    scv.tl.velocity_confidence(cd8)
    log("embed+confidence done")

    out_h5 = os.path.join(DATA, "laco_exp1_cd8t_velocity.h5ad")
    cd8.write_h5ad(out_h5); log(f"saved {out_h5}")

    # ---- plots ----
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    def savefig(fig, name):
        p=os.path.join(OUT,name); fig.savefig(p,dpi=150,bbox_inches="tight"); log(f"saved {p}"); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,7))
    scv.pl.velocity_embedding_stream(cd8,basis="umap",color="state",ax=ax,
        legend_loc="right margin",title="CD8 T velocity - Tpex->Tex states",show=False)
    savefig(fig,"cd8t_velocity_stream_state.png")
    fig,ax=plt.subplots(figsize=(8,7))
    scv.pl.velocity_embedding_stream(cd8,basis="umap",color="group",ax=ax,
        legend_loc="right margin",title="CD8 T velocity by group",show=False)
    savefig(fig,"cd8t_velocity_stream_group.png")
    log("DONE")

if __name__=="__main__":
    main()
