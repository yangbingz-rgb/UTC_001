# -*- coding: utf-8 -*-
"""
Build RNA-velocity AnnData for LACO_exp1 (mouse).
- Base = laco_exp1_merged.h5ad (mouse genes, 23240, has group/leiden/X_umap/X_pca)
- Transfer cell-type annotations (cell_type_final, singler_*) from laco_exp1_tcr_annotated.h5ad
- Merge spliced/unspliced/ambiguous layers from the 3 velocyto .loom files (mouse, 32285 genes)
- Save data/laco_exp1_velocity_base.h5ad
"""
import anndata as ad
import numpy as np
import scipy.sparse as sp
import os, sys, time

t0 = time.time()
DATA = r"C:\Users\ZYB\biomn\data"
LOOMBASE = os.path.join(DATA, "20260827 scRNA RNA seq with intron", "s2754a82001")
LOOMS = {
    "N":  os.path.join(LOOMBASE, "N",  "velocyto_N",  "sample_alignments_6BU2S.loom"),
    "C":  os.path.join(LOOMBASE, "C",  "velocyto_C",  "sample_alignments_4GJJ6.loom"),
    "LC": os.path.join(LOOMBASE, "LC", "velocyto_LC", "sample_alignments_I1BO8.loom"),
}

def log(m):
    print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)

# ---- 1. base (mouse genes) ----
log("load base merged.h5ad")
base = ad.read_h5ad(os.path.join(DATA, "laco_exp1_merged.h5ad"))
log(f"base: {base.shape}, X type {type(base.X).__name__}")

# ---- 2. transfer annotations from humanized tcr_annotated ----
log("load tcr_annotated (for cell-type labels)")
tc = ad.read_h5ad(os.path.join(DATA, "laco_exp1_tcr_annotated.h5ad"), backed="r")
# match by core barcode (obs_names both 'BC-1-group' form)
def core(n):
    return n.split("-")[0]
base_core = np.array([core(n) for n in base.obs_names])
tc_core = np.array([core(n) for n in tc.obs_names])
assert base.n_obs == tc.n_obs, (base.n_obs, tc.n_obs)
# build map tc->base index
tcmap = {c: i for i, c in enumerate(tc_core)}
order = [tcmap[c] for c in base_core]
assert all(tc_core[order] == base_core)
for col in ["cell_type_final", "singler_simple", "singler_main", "singler_fine", "scgpt_pred"]:
    if col in tc.obs.columns:
        base.obs[col] = tc.obs[col].values[order]
        log(f"  transferred obs {col}: {base.obs[col].astype(str).nunique()} cats")
    else:
        log(f"  (skip {col}: not in tcr_annotated)")

# ---- 3. merge loom layers ----
n_obs = base.n_obs
gene_order = list(base.var_names)          # 23240 mouse genes (target order)
gidx = {g: i for i, g in enumerate(gene_order)}

spliced = sp.lil_matrix((n_obs, len(gene_order)), dtype=np.float32)
unspliced = sp.lil_matrix((n_obs, len(gene_order)), dtype=np.float32)
ambiguous = sp.lil_matrix((n_obs, len(gene_order)), dtype=np.float32)

for grp in ["N", "C", "LC"]:
    log(f"read loom {grp}")
    lm = ad.read_loom(LOOMS[grp], sparse=True)
    lm.var_names_make_unique()
    # cell -> core barcode
    lm_core = np.array([(b.split(":", 1)[1] if ":" in b else b).rstrip("x") for b in lm.obs_names])
    # which base cells belong to this group
    grp_mask = (base.obs["group"].astype(str).values == grp)
    grp_base_idx = np.where(grp_mask)[0]
    # map loom core -> loom row
    lm_row = {c: i for i, c in enumerate(lm_core)}
    base_rows = []
    loom_rows = []
    for bi in grp_base_idx:
        r = lm_row.get(base_core[bi])
        if r is not None:
            base_rows.append(bi)
            loom_rows.append(r)
    base_rows = np.array(base_rows, dtype=np.int64)
    loom_rows = np.array(loom_rows, dtype=np.int64)
    log(f"  {grp}: matched {len(base_rows)}/{len(grp_base_idx)} cells")
    # column map: loom gene -> base gene idx (-1 = drop)
    col_map = np.array([gidx.get(g, -1) for g in lm.var_names], dtype=np.int64)
    keep = col_map >= 0
    new_col = col_map[keep]
    for layer, out in [("spliced", spliced), ("unspliced", unspliced), ("ambiguous", ambiguous)]:
        M = lm.layers[layer].tocsr()[loom_rows][:, keep].tocoo()
        rows = base_rows[M.row]
        cols = new_col[M.col]
        out += sp.coo_matrix((M.data, (rows, cols)), shape=(n_obs, len(gene_order)), dtype=np.float32).tocsr()
    log(f"  {grp}: layers merged")

base.layers["spliced"] = spliced.tocsr()
base.layers["unspliced"] = unspliced.tocsr()
base.layers["ambiguous"] = ambiguous.tocsr()
log("layers built")

# drop the 14 genes that had no loom hit (all-zero spliced+unspliced)
kept = np.where(np.asarray(spliced.sum(0)).ravel() + np.asarray(unspliced.sum(0)).ravel() > 0)[0]
log(f"genes with any spliced/unspliced signal: {len(kept)}/{len(gene_order)}")

out = os.path.join(DATA, "laco_exp1_velocity_base.h5ad")
base.write_h5ad(out)
log(f"saved -> {out}")
log(f"final obs cols: {list(base.obs.columns)}")
log("DONE")
