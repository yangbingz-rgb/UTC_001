# -*- coding: utf-8 -*-
"""CD8 T TCR clonality x Tpex->Tex enrichment analysis."""
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
import matplotlib as mpl
mpl.rcParams["figure.autolayout"] = False
plt.ioff()

import anndata as an
import numpy as np
import pandas as pd
import os, time
from scipy.stats import mannwhitneyu, spearmanr, fisher_exact

DATA = r"C:\Users\ZYB\biomn\data"
OUT = os.path.join(DATA, "velocity")
H5 = os.path.join(DATA, "laco_exp1_cd8t_velocity.h5ad")
TCH5 = os.path.join(DATA, "laco_exp1_tcr_annotated.h5ad")

def main():
    t0=time.time()
    def log(m): print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)
    cd8 = an.read_h5ad(H5)
    tc = an.read_h5ad(TCH5, backed="r")
    def ckey(b, g): return (b.split("-")[0], g)
    tc_names = list(tc.obs_names); tc_grp = tc.obs["group"].astype(str).values
    cd8_names = list(cd8.obs_names); cd8_grp = cd8.obs["group"].astype(str).values
    tc_keys = {ckey(tc_names[i], tc_grp[i]): i for i in range(tc.n_obs)}
    ok = all(ckey(cd8_names[i], cd8_grp[i]) in tc_keys for i in range(cd8.n_obs))
    log(f"all cd8 cells matched by (core,group): {ok}")
    tc_idx = [tc_keys[ckey(cd8_names[i], cd8_grp[i])] for i in range(cd8.n_obs)]
    for col in ["tcr_clonotype","has_tcr","TRBV","TRBJ","TRB_CDR3","TRAV","TRAJ","TRA_CDR3"]:
        cd8.obs[col] = tc.obs[col].values[tc_idx]

    tcr = cd8[cd8.obs["has_tcr"].astype(str) == "True"].copy()
    log(f"TCR+ CD8 T: {tcr.n_obs} cells, {tcr.obs['tcr_clonotype'].nunique()} clones")
    tcr.obs["clonotype"] = tcr.obs["tcr_clonotype"].astype(str)
    # clonotype size
    size = tcr.obs["clonotype"].value_counts()
    tcr.obs["clone_size"] = tcr.obs["clonotype"].map(size).astype(int)
    grp = tcr.obs["group"].astype(str).values
    state = tcr.obs["state"].astype(str).values
    smt = tcr.obs["stem_minus_tex"].values
    sizes = tcr.obs["clone_size"].values

    # overall state composition among TCR+ CD8 T
    log("TCR+ state counts: " + str(pd.Series(state).value_counts().to_dict()))

    # ---- clonotype-level table ----
    rows=[]
    for ct, g in tcr.obs.groupby("clonotype"):
        n=len(g); gg=g["group"].iloc[0]
        m=tcr.obs["clonotype"]==ct
        rows.append({"clonotype":ct,"group":gg,"n":int(n),
                     "stem_minus_tex":round(float(smt[m].mean()),3),
                     "Tpex%":round(100*(state[m]=='Tpex').mean(),1),
                     "Tex%":round(100*(state[m]=='Tex').mean(),1),
                     "Effector%":round(100*(state[m]=='Effector').mean(),1),
                     "TRBV":g["TRBV"].iloc[0],"TRBJ":g["TRBJ"].iloc[0],"TRB_CDR3":g["TRB_CDR3"].iloc[0]})
    ct_df=pd.DataFrame(rows).sort_values("n",ascending=False)
    ct_df.to_csv(os.path.join(OUT,"cd8t_clonotype_table.csv"),index=False)

    # ---- expanded vs singleton on stem_minus_tex ----
    def stat(mask, label):
        a=smt[mask]; b=smt[~mask]
        if len(a)>0 and len(b)>0:
            p=mannwhitneyu(a,b).pvalue
            log(f"{label}: n={mask.sum()} smt={a.mean():.3f} vs rest={b.mean():.3f} p={p:.2e}")
            return p
        return np.nan
    stat(sizes>=2, "expanded(>=2) vs singleton")
    stat(sizes>=3, "expanded(>=3) vs singleton")
    stat(sizes>=5, "expanded(>=5) vs singleton")
    # correlation size vs smt
    r,p=spearmanr(sizes, smt); log(f"Spearman clone_size vs stem_minus_tex: r={r:.3f} p={p:.2e}")
    # Tpex/Tex fraction expanded vs singleton (Fisher)
    for st in ["Tpex","Tex"]:
        m_exp=sizes>=3; m_sing=sizes==1
        for lane,mask in [("exp(>=3)",m_exp),("singleton",m_sing)]:
            pass
        # 2x2: state==st in expanded vs singleton
        table=[[ (m_exp & (state==st)).sum(), (m_exp & (state!=st)).sum()],
               [ (m_sing & (state==st)).sum(), (m_sing & (state!=st)).sum()]]
        try:
            orr,p=fisher_exact(table); log(f"Fisher {st}: expanded-vs-singleton OR={orr:.2f} p={p:.3e} (exp {st}%={100*(state[m_exp]==st).mean():.1f}, sing {st}%={100*(state[m_sing]==st).mean():.1f})")
        except Exception as e:
            log(f"Fisher {st} err {e}")

    # ---- top expanded clones: state composition ----
    print("\n=== top expanded clones (>=5) ===")
    top=ct_df[ct_df.n>=5].copy()
    print(top[["clonotype","group","n","stem_minus_tex","Tpex%","Tex%","TRBV","TRBJ","TRB_CDR3"]].to_string(index=False))
    # clones with Tpex enrichment or Tex enrichment
    tpex_clones=top[(top["Tpex%"]>20)].sort_values("Tpex%",ascending=False)
    tex_clones=top[(top["Tex%"]>70)].sort_values("Tex%",ascending=False)
    print("\n=== clones >=5 enriched in Tpex (>20%) ==="); print(tpex_clones[["clonotype","group","n","Tpex%","Tex%","stem_minus_tex"]].to_string(index=False))
    print("\n=== clones >=5 enriched in Tex (>70%) ==="); print(tex_clones[["clonotype","group","n","Tpex%","Tex%","stem_minus_tex"]].to_string(index=False))

    # ---- plots ----
    def savefig(fig,name):
        p=os.path.join(OUT,name); fig.savefig(p,dpi=150,bbox_inches="tight"); log(f"saved {p}"); plt.close(fig)
    # clone size vs smt (bubble: color group)
    fig,ax=plt.subplots(figsize=(7,6))
    for g,c in [("N","tab:blue"),("C","tab:orange"),("LC","tab:green")]:
        m=grp==g
        ax.scatter(sizes[m], smt[m], s=12+8*np.sqrt(sizes[m]), c=c, alpha=0.6, label=g)
    ax.set_xscale("log"); ax.set_xlabel("clonotype size (cells)"); ax.set_ylabel("stem_minus_tex")
    ax.set_title("CD8 T: clone expansion vs Tpex-Tex axis"); ax.legend()
    savefig(fig,"cd8t_clone_size_vs_axis.png")
    # smt by clone size class
    fig,ax=plt.subplots(figsize=(6,5))
    classes=[(sizes==1,"singleton"),((sizes>=2)&(sizes<5),"small(2-4)"),(sizes>=5,"expanded(>=5)")]
    data=[smt[mask] for mask,_ in classes]; labs=[l for _,l in classes]
    bp=ax.boxplot(data,tick_labels=labs,patch_artist=True,showmeans=True)
    for b in bp["boxes"]: b.set_alpha(0.4)
    ax.set_ylabel("stem_minus_tex"); ax.set_title("CD8 T stem-Tex axis by clone size")
    savefig(fig,"cd8t_axis_by_clone_size.png")
    log("DONE")

if __name__=="__main__":
    main()
