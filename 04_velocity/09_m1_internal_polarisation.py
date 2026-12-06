# -*- coding: utf-8 -*-
"""M1-like internal: anti-tumor (M1) vs immunosuppressive (M2-like) sub-fate, group comparison."""
import os, numpy as np, pandas as pd
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = r"C:\Users\ZYB\biomn\data\velocity"
a = ad.read_h5ad(os.path.join(OUT, "myeloid_subset_vel.h5ad"))
sub = np.where(pd.isna(a.obs["myeloid_subtype"]), "Mac_unlabeled", a.obs["myeloid_subtype"].astype(str))
grp = a.obs["group"].astype(str).values
m1 = (sub == "M1-like (NOS2/IL1B)")
genes = list(a.var_names)
gi = {g:i for i,g in enumerate(genes)}

anti = ["Nos2","Il1b","Tnf","Il12b","Cd40","Cd80","Cd86","H2-Aa","H2-Ab1","Cxcl9","Cxcl10","Stat1","Il6","Il18"]
sup  = ["Arg1","Mrc1","Cd163","Il10","Tgfb1","Vegfa","Cd274","Retnla","Il4ra","Mmp9","Ccl22","Ccl17","Spp1","Mrc2","Trem2","C1qa","C1qb","C1qc"]
anti = [g for g in anti if g in gi]; sup = [g for g in sup if g in gi]

X = a.X
if hasattr(X, "toarray"): X = X.toarray()
X = np.asarray(X)
m1_idx = np.where(m1)[0]
print("M1-like cells n =", len(m1_idx))

def zscore_cols(mat, cols):
    """z-score each gene across cells, return mean over genes."""
    mat = np.asarray(mat)
    vals = np.stack([mat[:, gi[c]] for c in cols], axis=1)  # (n, g)
    mu = vals.mean(axis=0); sd = vals.std(axis=0)+1e-9
    z = (vals - mu)/sd
    return z.mean(axis=1)

anti_score = zscore_cols(X[m1_idx], anti)
sup_score  = zscore_cols(X[m1_idx], sup)
diff = anti_score - sup_score
print("anti markers:", anti)
print("sup markers:", sup)

# build df
m1_df = pd.DataFrame({"group": grp[m1_idx], "anti": anti_score, "sup": sup_score, "diff": diff})
m1_df["polarization"] = np.where(diff > 0, "anti-tumor", "immunosuppressive")
print("\nM1-like group counts:")
print(m1_df.groupby("group").size().to_string())
print("\n=== anti-tumor vs immunosuppressive: mean score by group ===")
print(m1_df.groupby("group")[["anti","sup","diff"]].mean().round(3).to_string())
print("\n=== polarization fraction by group (row %) ===")
print(pd.crosstab(m1_df["group"], m1_df["polarization"], normalize="index").round(3).to_string())

# UMAP coords for M1-like cells
um = a.obsm["X_umap"][m1_idx]

fig, axes = plt.subplots(1,4, figsize=(22,5.5))
sc = axes[0].scatter(um[:,0], um[:,1], c=anti_score, s=6, cmap="Reds", linewidths=0)
axes[0].set_title("Anti-tumor / M1 score"); fig.colorbar(sc, ax=axes[0], fraction=0.05)
sc = axes[1].scatter(um[:,0], um[:,1], c=sup_score, s=6, cmap="Greens", linewidths=0)
axes[1].set_title("Suppressive / M2 score"); fig.colorbar(sc, ax=axes[1], fraction=0.05)
sc = axes[2].scatter(um[:,0], um[:,1], c=diff, s=6, cmap="RdBu_r", vmin=-max(abs(diff).max(),1e-9), vmax=max(abs(diff).max(),1e-9), linewidths=0)
axes[2].set_title("Anti-tumor minus suppressive"); fig.colorbar(sc, ax=axes[2], fraction=0.05)
# group colored
for g,c in [("N","#2E86AB"),("C","#f4d35e"),("LC","#d43f3a")]:
    m = m1_df["group"].values==g
    axes[3].scatter(um[m,0], um[m,1], s=6, c=c, linewidths=0, label=g)
axes[3].set_title("Group (M1-like)"); axes[3].legend(fontsize=8)
for ax in axes: ax.set_xlabel("UMAP-1"); ax.set_ylabel("UMAP-2")

# save M1-like df
m1_df.to_csv(os.path.join(OUT, "m1_like_polarization.csv"))
p = os.path.join(OUT, "m1_like_internal.png")
fig.tight_layout(); fig.savefig(p, dpi=160, bbox_inches="tight"); print("\nsaved", p)
print("DONE")
