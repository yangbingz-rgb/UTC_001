# -*- coding: utf-8 -*-
"""Refine myeloid annotation (monocyte vs macrophage/TAM vs DC vs neutrophil) + overview UMAP figures."""
import os, time, numpy as np, pandas as pd
import scanpy as sc
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = r"C:\Users\ZYB\biomn\data\pbmc_ascites"
t0 = time.time()
def log(m): print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)

sc.settings.verbosity = 0; sc.settings.n_jobs = 1

adata = sc.read_h5ad(os.path.join(OUT, "combined_annotated.h5ad"))
log(f"loaded {adata.shape}")

# quick overview figure (batch effect check)
fig, axes = plt.subplots(1, 3, figsize=(21, 6))
sc.pl.umap(adata, color="sample", ax=axes[0], show=False, legend_loc="on data", legend_fontsize=6, title="sample")
sc.pl.umap(adata, color="compartment", ax=axes[1], show=False, title="compartment")
sc.pl.umap(adata, color="celltype", ax=axes[2], show=False, title="celltype", legend_fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "overview_raw.png"), dpi=150); plt.close(fig)
log("overview_raw.png saved")

# ---- myeloid subset ----
# broad myeloid: mono/mac/dc/neutro by signatures (per cell, using log1p X)
genes = list(adata.var_names); gi = {g: i for i, g in enumerate(genes)}
def col(g):
    if g not in gi: return None
    c = adata.X[:, gi[g]]
    return np.asarray(c.toarray().ravel()) if sp.issparse(c) else np.asarray(c).ravel()

def sig(gs):
    cols = [col(g) for g in gs]
    cols = [c for c in cols if c is not None]
    if not cols: return np.zeros(adata.n_obs)
    return np.mean(cols, axis=0)

mono_sig = sig(["FCN1","S100A8","S100A9","VCAN","LYZ"])
mac_sig  = sig(["APOE","C1QA","C1QB","CD163","MRC1","SPP1","MARCO","TREM2"])
dc_sig   = sig(["CD1C","CLEC9A","FCER1A","CST3","FLT3","LILRA4","IRF8"])
neut_sig = sig(["FCGR3B","CSF3R","CEACAM8","G0S2","ELANE"])
t_sig    = sig(["CD3D","CD3E","TRAC"])
nk_sig   = sig(["NKG7","NCAM1","KLRD1","GNLY"])
b_sig    = sig(["MS4A1","CD79A","CD19"])

myeloid = (mono_sig > 0.3) | (mac_sig > 0.3) | (dc_sig > 0.3) | (neut_sig > 0.3)
myeloid &= ~((t_sig > 0.5) & (mono_sig < 0.2) & (mac_sig < 0.2))
log(f"myeloid candidates: {int(myeloid.sum())}")

sub = adata[myeloid].copy()
log(f"myeloid subset: {sub.shape}")

# re-cluster myeloid at moderate res
sc.pp.highly_variable_genes(sub, n_top_genes=2000, flavor="seurat")
s2 = sub[:, sub.var["highly_variable"]].copy()
sc.pp.scale(s2, max_value=10)
sc.tl.pca(s2, n_comps=30)
sc.pp.neighbors(s2, n_neighbors=20, n_pcs=20)
sc.tl.leiden(s2, resolution=0.6, key_added="myel_leiden")
sc.tl.umap(s2)
sub.obs["myel_leiden"] = s2.obs["myel_leiden"].values
sub.obsm["X_umap_m"] = s2.obsm["X_umap"]
log("myeloid re-cluster done")

# score fine myeloid signatures per myel cluster (on sub)
sub_genes = list(sub.var_names); sub_gi = {g: i for i, g in enumerate(sub_genes)}
def subcol(g):
    if g not in sub_gi: return None
    c = sub.X[:, sub_gi[g]]
    return np.asarray(c.toarray().ravel()) if sp.issparse(c) else np.asarray(c).ravel()
def cmean(g, mask):
    c = subcol(g)
    if c is None: return 0.0
    return float(c[mask].mean())

cl = sorted(sub.obs["myel_leiden"].astype(str).unique())
rows = []
for k in cl:
    m = (sub.obs["myel_leiden"].astype(str) == k).values
    rows.append({
        "cl": k, "n": int(m.sum()),
        "FCN1": cmean("FCN1", m), "S100A8": cmean("S100A8", m), "S100A9": cmean("S100A9", m),
        "FCGR3A": cmean("FCGR3A", m), "CX3CR1": cmean("CX3CR1", m),
        "APOE": cmean("APOE", m), "C1QA": cmean("C1QA", m), "C1QB": cmean("C1QB", m),
        "CD163": cmean("CD163", m), "MRC1": cmean("MRC1", m), "SPP1": cmean("SPP1", m),
        "TREM2": cmean("TREM2", m), "MARCO": cmean("MARCO", m),
        "CD1C": cmean("CD1C", m), "CLEC9A": cmean("CLEC9A", m), "LILRA4": cmean("LILRA4", m),
        "FCGR3B": cmean("FCGR3B", m), "CSF3R": cmean("CSF3R", m),
        "CD14": cmean("CD14", m), "LYZ": cmean("LYZ", m),
        "sample_comp": ",".join(sorted(set(sub.obs.loc[m, "compartment"].astype(str)))),
    })
mdf = pd.DataFrame(rows)
print("\n=== myeloid cluster scores ===")
print(mdf.to_string(index=False))
mdf.to_csv(os.path.join(OUT, "myeloid_cluster_scores.csv"), index=False)

# assign fine myeloid type
def myeloid_type(r):
    if r["FCGR3B"] > 1.5 or r["CSF3R"] > 1.5:
        return "Neutrophil"
    if r["LILRA4"] > 1.0 or r["CLEC9A"] > 1.0:
        return "DC"
    if r["CD1C"] > 0.8 and r["FCN1"] < 0.8:
        return "DC"
    mac = r["APOE"] + r["C1QA"] + r["C1QB"] + r["CD163"] + r["MRC1"] + r["SPP1"] + r["TREM2"] + r["MARCO"]
    mono = r["FCN1"] + r["S100A8"] + r["S100A9"]
    if mac > 1.2 and r["FCN1"] < 1.0 and mac > mono * 0.8:
        return "Mac/TAM"
    if r["FCGR3A"] > 1.2 and r["FCN1"] < 1.0 and r["CX3CR1"] > 0.8:
        return "ncMonocyte"
    return "Monocyte"

mdf["myel_type"] = mdf.apply(myeloid_type, axis=1)
tmap = dict(zip(mdf["cl"].astype(str), mdf["myel_type"]))
sub.obs["myel_type"] = sub.obs["myel_leiden"].astype(str).map(tmap).astype(str)
print("\nmyeloid type counts:")
print(sub.obs["myel_type"].value_counts().to_string())

# write fine myeloid annotation back to full adata
fine = pd.Series("nonmyeloid", index=adata.obs_names)
fine[sub.obs_names] = sub.obs["myel_type"].values
adata.obs["myel_type"] = fine.values
adata.uns["myeloid_colors"] = {}

# combined celltype_fine = myel_type if myeloid else celltype
adata.obs["celltype_fine"] = adata.obs.apply(
    lambda r: r["myel_type"] if r["myel_type"] != "nonmyeloid" else r["celltype"], axis=1)

# myeloid UMAP figure
fig, axes = plt.subplots(1, 3, figsize=(21, 6))
sc.pl.umap(sub, color="myel_type", ax=axes[0], show=False, title="myeloid type", legend_fontsize=8)
sc.pl.umap(sub, color="sample", ax=axes[1], show=False, title="sample", legend_loc="on data", legend_fontsize=5)
sc.pl.umap(sub, color="compartment", ax=axes[2], show=False, title="compartment")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "myeloid_umap.png"), dpi=150); plt.close(fig)
log("myeloid_umap.png saved")

adata.write_h5ad(os.path.join(OUT, "combined_fine.h5ad"))
sub.write_h5ad(os.path.join(OUT, "myeloid_fine.h5ad"))
log("saved combined_fine.h5ad + myeloid_fine.h5ad")
print("\nDONE")
