# -*- coding: utf-8 -*-
"""CD8 T Tpex->Tex analysis: differentiation axis (stem_minus_tex) + state composition per group."""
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
H5 = os.path.join(DATA, "laco_exp1_cd8t_velocity.h5ad")
scv.settings.verbosity = 1
scv.settings.n_jobs = 1

STEM = ["Tcf7","Sell","Slamf6","Il7r","Lef1","Ccr7"]
TEX  = ["Pdcd1","Tox","Havcr2","Lag3","Entpd1","Cd101","Tigit","Ctla4"]
EFF  = ["Gzmb","Gzmk","Prf1","Klrg1","Cx3cr1","Ccl5"]

def main():
    t0=time.time()
    def log(m): print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)
    ad = an.read_h5ad(H5)
    # ---- standard signature scoring: scanpy sc.tl.score_genes (AddModuleScore / Tirosh2016) ----
    # Computed on the denoised smoothed-moments layer (Ms); score = mean(gene_set) - mean(random control
    # set from the same expression bins), which is the standard Seurat/scanpy module score. More
    # reproducible/defensible than a plain arithmetic mean (used previously).
    def module_score(ad, names, key):
        genes = [g for g in names if g in ad.var_names]
        sc.tl.score_genes(ad, gene_list=genes, score_name=key, layer="Ms", ctrl_size=50, random_state=0)
    module_score(ad, STEM, "stem_score")
    module_score(ad, TEX, "tex_score")
    module_score(ad, EFF, "eff_score")
    ad.obs["stem_minus_tex"] = ad.obs["stem_score"] - ad.obs["tex_score"]
    grp=ad.obs["group"].astype(str).values

    # group summary
    rows=[]
    for g in ["N","C","LC"]:
        m=grp==g
        rows.append({"group":g,"n":int(m.sum()),
                     "stem_score":round(float(ad.obs['stem_score'].values[m].mean()),3),
                     "tex_score":round(float(ad.obs['tex_score'].values[m].mean()),3),
                     "eff_score":round(float(ad.obs['eff_score'].values[m].mean()),3),
                     "stem_minus_tex":round(float(ad.obs['stem_minus_tex'].values[m].mean()),3),
                     "Tpex%":round(100*(ad.obs.loc[m,'state']=='Tpex').mean(),1),
                     "Tex%":round(100*(ad.obs.loc[m,'state']=='Tex').mean(),1),
                     "Effector%":round(100*(ad.obs.loc[m,'state']=='Effector').mean(),1),
                     "Naive%":round(100*(ad.obs.loc[m,'state']=='Naive').mean(),1),
                     "Other%":round(100*(ad.obs.loc[m,'state']=='Other').mean(),1)})
    df=pd.DataFrame(rows)
    print("\n=== group summary ==="); print(df.to_string(index=False))
    lc=ad.obs["stem_minus_tex"].values[grp=='LC']; rest=ad.obs["stem_minus_tex"].values[grp!='LC']
    p=mannwhitneyu(lc,rest); log(f"Mann-Whitney LC vs N+C on stem_minus_tex: p={p.pvalue:.2e}")
    for g in ["N","C"]:
        pg=mannwhitneyu(ad.obs["stem_minus_tex"].values[grp=='LC'], ad.obs["stem_minus_tex"].values[grp==g])
        log(f"LC vs {g}: p={pg.pvalue:.2e}")
    df.to_csv(os.path.join(OUT,"cd8t_trajectory_summary.csv"),index=False)
    ad.write_h5ad(H5)

    # ---- plots ----
    def savefig(fig,name):
        p=os.path.join(OUT,name); fig.savefig(p,dpi=150,bbox_inches="tight"); log(f"saved {p}"); plt.close(fig)
    # UMAP colored by stem_minus_tex axis
    fig,ax=plt.subplots(figsize=(7,6))
    scv.pl.scatter(ad,basis="umap",c=ad.obs["stem_minus_tex"].values,ax=ax,color_map="RdBu_r",
                   title="CD8 T differentiation axis (stem - Tex)",show=False)
    savefig(fig,"cd8t_axis_umap.png")
    # stem_minus_tex by group boxplot
    fig,ax=plt.subplots(figsize=(6,5))
    data=[ad.obs["stem_minus_tex"].values[grp==g] for g in ["N","C","LC"]]
    bp=ax.boxplot(data,tick_labels=["N","C","LC"],patch_artist=True,showmeans=True)
    for b,c in zip(bp["boxes"],["tab:blue","tab:orange","tab:green"]):
        b.set_facecolor(c); b.set_alpha(0.4)
    ax.axhline(0,color="grey",ls="--"); ax.set_ylabel("stem_score - tex_score"); ax.set_title("CD8 T: higher = more stem-like / less exhausted")
    savefig(fig,"cd8t_axis_by_group_boxplot.png")
    # state composition stacked bar
    states=["Tpex","Naive","Effector","Other","Tex"]
    cmap={"Tpex":"#7e1e9c","Naive":"#1f77b4","Effector":"#2ca02c","Other":"#bdbdbd","Tex":"#d62728"}
    fig,ax=plt.subplots(figsize=(6,5))
    bottom=np.zeros(3)
    for s in states:
        vals=np.array([100*(ad.obs.loc[grp==g,'state']==s).mean() for g in ["N","C","LC"]])
        ax.bar(["N","C","LC"],vals,bottom=bottom,label=s,color=cmap[s])
        bottom+=vals
    ax.set_ylabel("% cells"); ax.set_title("CD8 T state composition"); ax.legend(loc="center left",bbox_to_anchor=(1,0.5))
    savefig(fig,"cd8t_state_composition.png")
    log("DONE")

if __name__=="__main__":
    main()
