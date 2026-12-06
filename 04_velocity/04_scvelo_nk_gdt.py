# -*- coding: utf-8 -*-
"""Separate NK and gdT RNA-velocity analyses for LACO_exp1 (mouse)."""
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
import matplotlib as mpl
mpl.rcParams["figure.autolayout"] = False
plt.ioff()

import scvelo as scv
import scanpy as sc
import anndata as an
import numpy as np
import pandas as pd
import scipy.sparse as sp
import os, time
from scipy.stats import mannwhitneyu

DATA = r"C:\Users\ZYB\biomn\data"
OUT = os.path.join(DATA, "velocity")
os.makedirs(OUT, exist_ok=True)
BASE = os.path.join(DATA, "laco_exp1_velocity_base.h5ad")
scv.settings.verbosity = 1
scv.settings.n_jobs = 1

EXH = ["Pdcd1","Tox","Havcr2","Lag3","Entpd1","Cd101","Tigit","Ctla4"]
CYT = ["Gzmb","Gzmk","Prf1","Klrg1","Nkg7","Ccl5"]
NKMAT = ["Ncr1","Klrb1c","Eomes"]
GDTID = ["Trdc","Tcrd","Cd3e"]

def run(sub, name):
    t0=time.time()
    def log(m): print(f"[{time.time()-t0:6.1f}s] [{name}] {m}", flush=True)
    log(f"subset {sub.shape} group counts {sub.obs['group'].value_counts().to_dict()}")

    # clear inherited corrupted neighbor graph / pca / umap from subset
    for k in list(sub.obsp.keys()): sub.obsp.pop(k, None)
    for k in ['X_pca','X_umap','velocity_umap']:
        if k in sub.obsm: sub.obsm.pop(k, None)

    scv.pp.filter_and_normalize(sub, min_shared_counts=20)
    sc.pp.highly_variable_genes(sub, n_top_genes=min(1000, sub.n_vars-1), flavor="seurat")
    npcs=min(30, sub.n_obs-2); nn=min(30, max(10, int(sub.n_obs**0.5)))
    sc.tl.pca(sub, n_comps=npcs)
    sc.pp.neighbors(sub, n_neighbors=nn, n_pcs=npcs)
    scv.pp.moments(sub, n_pcs=None, n_neighbors=None)

    gi={g:i for i,g in enumerate(sub.var_names)}
    Ms=sub.layers["Ms"]; Ms=Ms.toarray() if sp.issparse(Ms) else np.asarray(Ms)
    def score(names):
        cols=[gi[g] for g in names if g in gi]
        return Ms[:,cols].mean(1) if cols else np.zeros(sub.n_obs)
    sub.obs["exh_score"]=score(EXH); sub.obs["cyt_score"]=score(CYT)

    sc.tl.umap(sub)
    scv.tl.velocity(sub, mode="deterministic")
    scv.tl.velocity_graph(sub)
    try:
        scv.tl.velocity_embedding(sub, basis="umap")
    except Exception as e:
        log(f"velocity_embedding skipped: {e}")
    try:
        scv.tl.velocity_confidence(sub)
    except Exception as e:
        log(f"velocity_confidence skipped: {e}")
    log(f"velocity done, layers {list(sub.layers.keys())}")

    out_h5=os.path.join(DATA,f"laco_exp1_{name}_velocity.h5ad")
    sub.write_h5ad(out_h5); log(f"saved {out_h5}")

    grp=sub.obs["group"].astype(str).values
    rows=[]
    for g in ["N","C","LC"]:
        m=grp==g
        if m.sum()==0: continue
        rows.append({"group":g,"n":int(m.sum()),
                     "exh_score":round(float(sub.obs['exh_score'].values[m].mean()),3),
                     "cyt_score":round(float(sub.obs['cyt_score'].values[m].mean()),3),
                     "vel_confidence":round(float(sub.obs['velocity_confidence'].values[m].mean()),3)})
    df=pd.DataFrame(rows); print(f"\n[{name}] group summary:"); print(df.to_string(index=False))
    df.to_csv(os.path.join(OUT,f"{name}_group_summary.csv"),index=False)

    # group significance on exh_score
    lc=sub.obs["exh_score"].values[grp=='LC']; rest=sub.obs["exh_score"].values[grp!='LC']
    if len(lc)>0 and len(rest)>0:
        p=mannwhitneyu(lc,rest); log(f"LC vs N+C on exh_score: p={p.pvalue:.2e}")

    def savefig(fig,name2):
        p=os.path.join(OUT,name2); fig.savefig(p,dpi=150,bbox_inches="tight"); log(f"saved {p}"); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,6))
    scv.pl.velocity_embedding_stream(sub,basis="umap",color="group",ax=ax,
        legend_loc="right margin",title=f"{name} velocity by group",show=False)
    savefig(fig,f"{name}_velocity_stream.png")

# --- run ---
def main():
    ad=an.read_h5ad(BASE)
    gi={g:i for i,g in enumerate(ad.var_names)}
    # ensure Ms/Mu not needed; velocity_base has raw spliced/unspliced. compute on the fly in run().
    ss=ad.obs["singler_simple"].astype(str).values
    for name, mask in [("nk", ss=="NK"), ("gdt", ss=="gdT")]:
        sub=ad[mask].copy()
        if sub.n_obs==0: 
            print(f"[{name}] empty"); continue
        # precompute raw layers are present in velocity_base (spliced/unspliced). But Ms not yet. 
        run(sub, name)
    print("DONE")

if __name__=="__main__":
    main()
