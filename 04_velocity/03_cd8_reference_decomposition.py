# -*- coding: utf-8 -*-
"""Decompose the CD8 T 'Other' state (LACO_exp1): sub-cluster and classify by known
CD8 T memory/effector/exhaustion markers, and report composition per group (N/C/LC)."""
import os, sys, numpy as np, pandas as pd, scanpy as sc
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scipy.sparse as sp

DATA = r"C:\Users\ZYB\biomn\data"
OUT  = r"C:\Users\ZYB\biomn\data\velocity\other_decompose"
os.makedirs(OUT, exist_ok=True)
sc.settings.verbosity = 0; sc.settings.n_jobs = 1

a = sc.read_h5ad(os.path.join(DATA, "laco_exp1_cd8t_velocity.h5ad"))
print("loaded", a.shape)

# ---- layer / expression check ----
print("X type:", type(a.X), "dtype:", getattr(a.X, "dtype", None))
if sp.issparse(a.X):
    print("X[0] nonzeros:", a.X[0].nnz)
print("Ms present:", "Ms" in a.layers)
X = a.X
def col(g):
    if g not in a.var_names: return np.zeros(a.n_obs)
    c = X[:, a.var_names.get_loc(g)]
    return np.asarray(c.toarray().ravel()) if sp.issparse(c) else np.asarray(c).ravel()

# quick sanity: Tcf7 / Sell / Gzmb mean log1p
for g in ["Tcf7","Sell","Ccr7","Il7r","Gzmb","Klrg1","Cx3cr1","Pdcd1","Tox"]:
    print(f"  {g}: mean {col(g).mean():.3f}")

# ---- subset Other ----
oth = a[a.obs["state"]=="Other"].copy()
print("\nOther cells:", oth.n_obs, " by group:", oth.obs["group"].value_counts().to_dict())

# ---- marker signature scores (log1p mean) ----
def score(gs, ad=None):
    ad = ad if ad is not None else oth
    gens = [g for g in gs if g in ad.var_names]
    if not gens: return np.zeros(ad.n_obs)
    m = np.mean([np.asarray((ad.X[:,ad.var_names.get_loc(g)].toarray().ravel()) if sp.issparse(ad.X) else ad.X[:,ad.var_names.get_loc(g)].ravel()) for g in gens], axis=0)
    return m

MEM = ["Tcf7","Sell","Ccr7","Il7r","Lef1","Cd44"]        # memory / stem
EFF = ["Gzmb","Gzmk","Klrg1","Cx3cr1","Prf1","Nkg7","Ccl5","Ifng","Tbx21"]  # effector / Tem
EXH = ["Pdcd1","Tox","Havcr2","Lag3","Tigit","Ctla4","Entpd1","Cd101"]     # exhausted
PROLIF = ["Mki67","Stmn1","Top2a"]                                          # proliferating
for nm, gs in {"MEM":MEM,"EFF":EFF,"EXH":EXH,"PROLIF":PROLIF}.items():
    oth.obs["s_"+nm] = score(gs)

# ---- sub-cluster the Other cells (re-embed on log1p X) ----
# Use HVG within Other subset on X
sc.pp.highly_variable_genes(oth, n_top_genes=2000, flavor="seurat")
sub = oth[:, oth.var["highly_variable"]].copy()
sc.pp.scale(sub, max_value=10)
sc.tl.pca(sub, n_comps=30)
sc.pp.neighbors(sub, n_neighbors=25, n_pcs=25)
sc.tl.leiden(sub, resolution=1.0, key_added="other_cl")
sc.tl.umap(sub)
oth.obs["other_cl"] = sub.obs["other_cl"].values
oth.obsm["X_umap_other"] = sub.obsm["X_umap"]
oth.uns["neighbors"] = sub.uns["neighbors"]
oth.obsp["distances"] = sub.obsp["distances"]; oth.obsp["connectivities"] = sub.obsp["connectivities"]
oth.write_h5ad(os.path.join(OUT, "other_subclustered.h5ad"))
print("\nother subclusters:", oth.obs["other_cl"].value_counts().to_dict())

# ---- per-cluster marker profile ----
key = ["Tcf7","Sell","Ccr7","Il7r","Cd44","Lef1","Gzmb","Gzmk","Klrg1","Cx3cr1","Prf1","Nkg7","Ccl5","Ifng",
       "Pdcd1","Tox","Havcr2","Lag3","Tigit","Ctla4","Entpd1","Cd101","Mki67","Stmn1","Tbx21","Eomes","Cd8a","Cd69"]
rows = []
for cl in sorted(oth.obs["other_cl"].astype(str).unique()):
    m = (oth.obs["other_cl"].astype(str)==cl).values
    r = {"cl":cl, "n":int(m.sum()),
         "MEM":float(oth.obs["s_MEM"].values[m].mean()),
         "EFF":float(oth.obs["s_EFF"].values[m].mean()),
         "EXH":float(oth.obs["s_EXH"].values[m].mean()),
         "PROLIF":float(oth.obs["s_PROLIF"].values[m].mean())}
    for g in key:
        if g in oth.var_names:
            cv = oth.X[:, oth.var_names.get_loc(g)]
            r[g] = float((cv.toarray().ravel() if sp.issparse(cv) else np.asarray(cv).ravel())[m].mean())
    rows.append(r)
df = pd.DataFrame(rows)
print("\n=== Other subcluster marker profile ===")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(df[["cl","n","MEM","EFF","EXH","PROLIF"]+key].round(2).to_string(index=False))
df.round(3).to_csv(os.path.join(OUT, "other_subcluster_profile.csv"), index=False)

# ---- per-cluster group composition ----
gc = pd.crosstab(oth.obs["other_cl"], oth.obs["group"])
gfrac = gc.div(gc.sum(axis=1), axis=0).round(3)
print("\n=== per-subcluster group count ===")
print(gc.to_string())
print("\n=== per-subcluster group fraction ===")
print(gfrac.to_string())
gc.to_csv(os.path.join(OUT, "other_subcluster_group_counts.csv"))
gfrac.to_csv(os.path.join(OUT, "other_subcluster_group_frac.csv"))

# ---- classify each cluster into a coarse subtype ----
def label(r):
    if r["PROLIF"]>0.4 and r["PROLIF"]>r["MEM"] and r["PROLIF"]>r["EFF"]:
        return "Prolif"
    if r["EXH"]>0.5 and r["MEM"]<0.3 and r["EXH"]>r["EFF"]:
        return "Tex-like"
    if r["MEM"]>0.5 and r["EFF"]>0.5:
        return "Memory-eflector (Tcm/Tem)"
    if r["MEM"]>0.5 and r["Cd44"]>0.3 and r["EFF"]<0.5:
        return "Tcm-like (Cd44+Sell/Tcf7+)"
    if r["MEM"]>0.5 and r["Cd44"]<=0.3:
        return "Naive-like (Cd44-)"
    if r["EFF"]>0.6 and r["MEM"]<0.3:
        return "Tem/effector-like"
    if r["EFF"]>0.4 and r["MEM"]>0.2:
        return "Mixed effector-memory"
    return "low/transitional"
df["subtype"] = df.apply(label, axis=1)
print("\n=== classified subtypes ===")
print(df[["cl","n","subtype"]].to_string(index=False))

# ---- aggregate: composition of 'Other' overall + group composition within each subtype ----
smap = dict(zip(df["cl"].astype(str), df["subtype"]))
oth.obs["other_subtype"] = oth.obs["other_cl"].astype(str).map(smap)
sub_comp = pd.crosstab(oth.obs["other_subtype"], oth.obs["group"])
sub_comp["total"] = sub_comp.sum(axis=1)
sub_comp["pct_of_Other"] = (100*sub_comp["total"]/oth.n_obs).round(1)
print("\n=== 'Other' composition (all) ===")
print(sub_comp.sort_values("total", ascending=False).to_string())

# group fraction of each subtype (within-group % of the CD8 T pool and of Other)
per_group_other = pd.crosstab(oth.obs["group"], oth.obs["other_subtype"])  # cells
g_other_frac = per_group_other.div(per_group_other.sum(axis=1), axis=0).round(3)
print("\n=== within-group % of 'Other' (which subtype dominates) ===")
print(g_other_frac.to_string())
sub_comp.round(3).to_csv(os.path.join(OUT, "other_composition_by_group.csv"))

# ---- figures ----
fig, axes = plt.subplots(1, 3, figsize=(20, 5.5))
sc.pl.umap(oth, color="other_cl", ax=axes[0], show=False, title="Other sub-clusters", legend_fontsize=7)
sc.pl.umap(oth, color="other_subtype", ax=axes[1], show=False, title="Other subtype", legend_fontsize=7)
sc.pl.umap(oth, color="group", ax=axes[2], show=False, title="group", legend_fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "other_subtype_umap.png"), dpi=150); plt.close(fig)
print("\nfig saved")

print("\nDONE")
