# -*- coding: utf-8 -*-
"""
Stage 1: Monocyte -> mature TAM 髓系子集 + 局部拓扑 + UMAP + 扩散伪时间。
从 velocity_base（鼠基因, spliced/unspliced）子集 Monocyte+Macrophage，
挂 mac_subtype（core_barcode+group 对齐），重建髓系拓扑。
输出: data/velocity/myeloid_subset.h5ad + UMAP/伪时间图
"""
import os, time, numpy as np, pandas as pd, scipy.sparse as sp
import anndata as ad
import scanpy as sc
import scvelo as scv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = r"C:\Users\ZYB\biomn\data"
OUT  = os.path.join(DATA, "velocity")
os.makedirs(OUT, exist_ok=True)
t0 = time.time()
def log(m): print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)

sc.settings.verbosity = 0
scv.settings.verbosity = 0
scv.settings.n_jobs = 1
sc.settings.n_jobs = 1

def core(n): return n.split('-')[0]

log("load velocity_base")
vb = ad.read_h5ad(os.path.join(DATA, "laco_exp1_velocity_base.h5ad"))
log(f"vb shape {vb.shape}")

# ---- subset Monocyte + Macrophage ----
ct = vb.obs["cell_type_final"].astype(str)
mask = ct.isin(["Monocyte", "Macrophage"]).values
my = vb[mask].copy()
log(f"myeloid subset shape {my.shape}  (Monocyte={int(ct[mask].eq('Monocyte').sum())}, Macrophage={int(ct[mask].eq('Macrophage').sum())})")

# ---- attach mac_subtype via core+group ----
mac = ad.read_h5ad(os.path.join(DATA, "laco_exp1_mac_sub.h5ad"))
mac_key = [core(n) + "_" + g for n, g in zip(mac.obs_names, mac.obs["group"].astype(str))]
mac_map = pd.Series(mac.obs["mac_subtype"].astype(str).values, index=mac_key)
my_key = [core(n) + "_" + g for n, g in zip(my.obs_names, my.obs["group"].astype(str))]
sub_vals = mac_map.reindex(my_key).values
my.obs["myeloid_subtype"] = np.where(ct[mask].values == "Monocyte", "Monocyte", sub_vals)
my.obs["mac_subtype"] = sub_vals
log(f"mac_subtype mapped: {pd.Series(my.obs['mac_subtype']).notna().sum()} / {my.n_obs}")

# ---- scVelo pipeline (subset topology) ----
log("filter_and_normalize")
scv.pp.filter_and_normalize(my, min_shared_counts=20)
log(f"after F&N {my.shape}")
log("HVG")
sc.pp.highly_variable_genes(my, n_top_genes=2500, flavor="seurat")
log("moments (pca+neighbors)")
scv.pp.moments(my, n_pcs=30, n_neighbors=30)

# UMAP on the subset PC space for clean display
log("UMAP")
sc.tl.umap(my)
log("diffmap + dpt")
sc.tl.diffmap(my, n_comps=15)
# root at Monocyte by finding the Monocyte cell nearest the Monocyte centroid in diffusion space
emb = my.obsm["X_diffmap"]
mo = my.obs["myeloid_subtype"].astype(str).eq("Monocyte").values
root_idx = np.where(mo)[0]
mo_centroid = emb[mo].mean(0)
root_i = root_idx[np.argmin(np.linalg.norm(emb[root_idx] - mo_centroid, axis=1))]

# try DPT; fallback to a signed diffusion-axis pseudotime if branch detection fails
my.uns["dpt_root"] = root_i
try:
    sc.tl.dpt(my, n_dcs=10, n_branchings=0)
    log("DPT done (n_branchings=0)")
    dpt = my.obs["dpt_pseudotime"].astype(float).values
    # ensure root at Monocyte: orient so Monocyte is smallest
    if not np.isnan(dpt).all():
        dpt[np.isnan(dpt)] = np.nanmax(dpt[np.isfinite(dpt)])
        if np.nanmean(dpt[mo]) > np.nanmean(dpt[~mo]):
            dpt = np.nanmax(dpt) - dpt
    my.obs["dpt_pseudotime"] = dpt
    log("DPT oriented to Monocyte root")
except Exception as e:
    log(f"DPT failed ({e}); fallback to signed diffmap-axis pseudotime")
    dc1 = emb[:, 0]
    # orient sign so Monocyte is low
    dpt = dc1 - dc1[root_i]
    if np.mean(dpt[mo]) > np.mean(dpt[~mo]):
        dpt = -dpt
    dpt = dpt - dpt.min()
    my.obs["dpt_pseudotime"] = dpt
    log("fallback pseudotime computed")

# save checkpoint
my.write_h5ad(os.path.join(OUT, "myeloid_subset.h5ad"))
log("saved myeloid_subset.h5ad")

# ---- plots: subtype + group + pseudotime UMAP ----
# 保留 np.where 得到的 myeloid_subtype（Monocyte + 各 mac 亚型），只处理 NaN
sub = my.obs["myeloid_subtype"].astype(str).replace("nan", "Mac_unlabeled")
my.obs["myeloid_subtype_plot"] = pd.Categorical(sub,
    categories=[c for c in ("Monocyte","Monocyte-derived","Inflammatory chemokine",
        "M1-like (NOS2/IL1B)","SPP1+ TAM","C1q+ TAM","ISG/IFN","Proliferating","Mac_unlabeled")
        if c in set(sub)])

fig, axes = plt.subplots(1, 3, figsize=(22, 6.5))
sc.pl.umap(my, color="myeloid_subtype_plot", ax=axes[0], show=False, frameon=False,
           legend_loc="on data", title="Myeloid subtype (subset UMAP)")
sc.pl.umap(my, color="group", ax=axes[1], show=False, frameon=False, title="Group")
sc.pl.umap(my, color="dpt_pseudotime", ax=axes[2], show=False, frameon=False,
           color_map="viridis", title="Diffusion pseudotime (root=Monocyte)")
for ax in axes: ax.set_xlabel(""); ax.set_ylabel("")
fig.tight_layout()
p = os.path.join(OUT, "myeloid_subset_overview.png")
fig.savefig(p, dpi=150, bbox_inches="tight")
log(f"saved {p}")

# monocyte fraction / pseudotime summary by subtype
print("\n=== DPT pseudotime by subtype ===")
print(my.obs.groupby("myeloid_subtype_plot", observed=True)["dpt_pseudotime"].agg(["count","mean","median","min","max"]).to_string())
print("\n=== group x subtype (row %) ===")
print(pd.crosstab(my.obs["group"], my.obs["myeloid_subtype_plot"], normalize="index").round(3).to_string())

log("STAGE1 DONE")
