# -*- coding: utf-8 -*-
import os, sys, warnings
import numpy as np, pandas as pd
import anndata as an, scanpy as sc, scvelo as scv
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
scv.settings.verbosity=0; scv.settings.n_jobs=1; sc.settings.n_jobs=1
plt.ioff()

def main():
    DATA=r"C:\Users\ZYB\biomn\data"; OUT=os.path.join(DATA,"velocity","myeloid_clean"); os.makedirs(OUT,exist_ok=True)
    a=an.read_h5ad(os.path.join(DATA,"laco_exp1_velocity_base.h5ad"))
    m=a[a.obs["singler_simple"].isin(["Monocyte","Macrophage"])].copy()
    m.obs["group"]=m.obs["group"].astype(str)
    print("myeloid n=",m.n_obs, m.obs["group"].value_counts().to_dict())
    def gx(g):
        if g not in m.var_names: return None
        i=list(m.var_names).index(g); x=m.X[:,i]
        if hasattr(x,"toarray"): x=x.toarray()
        return np.asarray(x).ravel()
    mask=np.zeros(m.n_obs,bool)
    for g,th in [("Cd3e",1.0),("Cd8a",1.0),("Trdc",1.0),("Ncr1",0.5),("Ms4a1",1.5)]:
        x=gx(g)
        if x is not None: mask |= (x>th)
    print("contamination removed:", int(mask.sum()), "(%.1f%%)"%(100*mask.mean()))
    m=m[~mask].copy(); print("clean n=",m.n_obs, m.obs["group"].value_counts().to_dict())
    sc.pp.filter_cells(m,min_genes=200); sc.pp.filter_genes(m,min_cells=3)
    scv.pp.filter_and_normalize(m,min_shared_counts=20)
    sc.pp.highly_variable_genes(m,n_top_genes=1000,flavor="seurat")
    m=m[:,m.var["highly_variable"]].copy()
    sc.tl.pca(m,n_comps=30,random_state=0)
    sc.pp.neighbors(m,n_neighbors=20,n_pcs=30,random_state=0)
    scv.pp.moments(m,n_pcs=30,n_neighbors=20)
    scv.tl.velocity(m,mode="deterministic")
    scv.tl.velocity_graph(m,n_jobs=1)
    scv.tl.velocity_confidence(m)
    gcol={"N":"#6baed6","C":"#9e9ac8","LC":"#d62728"}; order=["N","C","LC"]
    m.obs["group"]=pd.Categorical(m.obs["group"],categories=order); m.uns["group_colors"]=[gcol[g] for g in order]
    fig,axes=plt.subplots(1,2,figsize=(15,6))
    scv.pl.velocity_embedding_stream(m,basis="umap",color="group",ax=axes[0],legend_loc="right",title="Myeloid clean velocity (n=%d)"%m.n_obs,show=False,frameon=False)
    sc.pl.umap(m,color="velocity_confidence",ax=axes[1],cmap="viridis",legend_loc="right",title="velocity-confidence",show=False)
    fig.tight_layout(); fig.savefig(os.path.join(OUT,"myeloid_clean_velocity_stream.png"),dpi=200,bbox_inches="tight"); plt.close(fig)
    print("\ngroup summary:")
    print(m.obs.groupby("group")[["velocity_confidence","velocity_length"]].mean().round(3).to_string())
    G=["Lyz2","C1qa","Apoe","Spp1","Mrc1","Cd163","Nos2","Il1b","Tnf","Isg15","Mki67","Ly6c2","Cd14","Fcgr1","H2-Aa","Cxcl10","Cd68","Cd80","Cd86","Csf1r","Adgre1","Il10","Tgfb1"]
    rows=[]
    for g in G:
        if g in m.var_names:
            i=list(m.var_names).index(g); x=m.X[:,i]
            if hasattr(x,"toarray"): x=x.toarray()
            x=np.asarray(x).ravel()
            rows.append({"gene":g,"N":x[m.obs["group"]=="N"].mean(),"C":x[m.obs["group"]=="C"].mean(),"LC":x[m.obs["group"]=="LC"].mean()})
    Gd=pd.DataFrame(rows).set_index("gene"); Gd.to_csv(os.path.join(OUT,"myeloid_group_genes.csv"))
    print("\nkey genes (mean log1p-CPM by group):"); print(Gd.round(2).to_string())
    m.write(os.path.join(OUT,"myeloid_clean_velocity.h5ad"))
    print("saved to",OUT)

if __name__ == "__main__":
    main()
