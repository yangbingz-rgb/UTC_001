# -*- coding: utf-8 -*-
"""
CellRank fate branching via direct absorption probability.
velocity kernel transition matrix -> 全体细胞分终态(=各亚型, 除 Monocyte-derived) ->
求解 Monocyte-derived 细胞对每个终态的吸收概率 (=命运)。
避免 GPCCA 稠密 Schur（无 petsc4py/slepc4py 时太慢）。
"""
import os, time, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.linalg import spsolve
import anndata as ad
import cellrank
import cellrank.kernels as kernels
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = r"C:\Users\ZYB\biomn\data\velocity"
t0 = time.time()
def log(m): print(f"[{time.time()-t0:6.1f}s] {m}", flush=True)

def main():
    cellrank.settings.n_jobs = 1
    a = ad.read_h5ad(os.path.join(OUT, "myeloid_subset_vel.h5ad"))
    a.obs["myeloid_subtype_plot"] = np.where(pd.isna(a.obs["myeloid_subtype"]), "Mac_unlabeled", a.obs["myeloid_subtype"].astype(str))
    sub = a.obs["myeloid_subtype_plot"].astype(str).values
    log(f"loaded {a.shape}")

    # ---- velocity kernel transition matrix ----
    log("VelocityKernel transition")
    vk = kernels.VelocityKernel(a).compute_transition_matrix()
    T = vk.transition_matrix
    log(f"transition matrix {T.shape} type {type(T).__name__}")
    if sp.issparse(T):
        T = T.tocsr()
    else:
        T = sp.csr_matrix(np.asarray(T))
    # row-normalize
    rs = np.asarray(T.sum(axis=1)).ravel()
    rs[rs == 0] = 1.0
    T = sp.diags(1.0 / rs).dot(T).tocsr()
    log("transition row-normalized")

    # ---- terminal groups = all subtypes except Monocyte-derived (source) ----
    ALL = sorted(set(sub))
    mature = ["SPP1+ TAM", "C1q+ TAM", "M1-like (NOS2/IL1B)", "Inflammatory chemokine", "ISG/IFN"]
    source = "Monocyte-derived"
    transient_mask = (sub == source)
    term_groups = [g for g in ALL if g != source]
    trans_idx = np.where(transient_mask)[0]
    log(f"transient (Monocyte-derived) n={len(trans_idx)}, terminal groups={term_groups}")

    # map each terminal group -> cell indices
    group_idx = {}
    for g in term_groups:
        group_idx[g] = np.where(sub == g)[0]

    # ---- absorption solve for MD (transient) cells ----
    # f_k = (I - Q)^{-1} R_k ; Q = T[trans,trans], R_k = T[trans, term_k]
    n_t = len(trans_idx)
    if n_t == 0:
        log("no transient cells"); return
    Q = T[trans_idx][:, trans_idx]
    A = sp.eye(n_t) - Q
    A = A.tocsc()
    fate = np.zeros((n_t, len(term_groups)))
    for j, g in enumerate(term_groups):
        term_j = group_idx[g]
        R = T[trans_idx][:, term_j]
        # solve (I-Q) f = R * 1  (sum over terminal group cells)
        b = np.asarray(R.sum(axis=1)).ravel()
        try:
            f = spsolve(A, b)
        except Exception as e:
            log(f"spsolve {g} failed ({e}); using spsolve with umfpack off")
            f = sp.linalg.spsolve(A.tocsc(), b, use_umfpack=False)
        fate[:, j] = np.maximum(f, 0)
    # normalize rows to sum 1
    sums = fate.sum(axis=1)
    sums[sums == 0] = 1.0
    fate = fate / sums[:, None]
    log("absorption solved")

    fate_df = pd.DataFrame(fate, index=a.obs_names[trans_idx], columns=term_groups)

    # ---- report ----
    print("\n=== Monocyte-derived 命运分岔：平均吸收概率 → 各终态组 ===")
    mean_fate = fate_df.mean().sort_values(ascending=False)
    for g, v in mean_fate.items():
        print(f"  {g:28s} {v:.4f}  ({v*100:.1f}%)")
    msum = mean_fate[[g for g in mean_fate.index if g in mature]].sum() if any(g in mean_fate.index for g in mature) else 0.0
    print(f"\n  --> 合计流向成熟 TAM (SPP1/C1q/M1-like/Inflam/ISG): {msum:.4f} ({msum*100:.1f}%)")

    # save
    fate_df.to_csv(os.path.join(OUT, "cellrank_md_fate.csv"))
    # build per-cell fate matrix aligned to all cells, then store
    full = np.zeros((a.n_obs, len(term_groups)))
    full[trans_idx] = fate
    a.obsm["md_fate"] = full
    for j, g in enumerate(term_groups):
        a.obs[f"fate_{g.replace(' ','_').replace('(','').replace(')','').replace('/','_')}"] = full[:, j]
    a.write_h5ad(os.path.join(OUT, "myeloid_cellrank.h5ad"))
    log("saved myeloid_cellrank.h5ad (with fate_* obs cols)")

    # ---- plots: fate probability UMAP for top mature subtypes ----
    # choose top 4 mature terminal groups
    order = [g for g in mean_fate.index if g in mature]
    order += [g for g in mean_fate.index if g not in mature]
    top = order[:4]
    x = a.obsm["X_umap"]
    fig, axes = plt.subplots(1, len(top)+1, figsize=(6*(len(top)+1), 5.5))
    for i, g in enumerate(top):
        col = f"fate_{g.replace(' ','_').replace('(','').replace(')','').replace('/','_')}"
        vals = full[:, term_groups.index(g)]
        s = axes[i].scatter(x[:,0], x[:,1], c=vals, s=4, cmap="magma_r", linewidths=0)
        axes[i].set_title(f"MD fate -> {g}", fontsize=9)
        fig.colorbar(s, ax=axes[i], fraction=0.046, pad=0.04)
    axes[len(top)].scatter(x[:,0], x[:,1], c="lightgray", s=4, linewidths=0)
    md = transient_mask
    axes[len(top)].scatter(x[md,0], x[md,1], c="tab:red", s=8, linewidths=0, label="Monocyte-derived (source)")
    axes[len(top)].set_title("Monocyte-derived (source)", fontsize=9); axes[len(top)].legend(fontsize=7)
    for ax in axes: ax.set_xlabel("UMAP-1"); ax.set_ylabel("UMAP-2")
    fig.tight_layout()
    p = os.path.join(OUT, "cellrank_fate_probabilities.png")
    fig.savefig(p, dpi=150, bbox_inches="tight")
    log(f"saved {p}")

    log("DONE")

if __name__ == "__main__":
    main()
