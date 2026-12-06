"""用真实 MC38 肿瘤免疫参考（GSE234875）注释 LACO（复用已落盘查询嵌入）。

与 annotate_laco_tm.py 同理，但参考换成 MC38 TME 免疫参考。
参考已含 CD8/Treg/gdT/NK/DC/pDC 等细分标签，无 CD4 helper —— 事后补 CD4。
"""
import argparse
import os
import time

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.neighbors import KNeighborsClassifier

sc.settings.verbosity = 1

QUERY_H5AD = "data/laco_exp1_human_rawcounts.h5ad"
QUERY_EMB_NPY = "data/laco_exp1_query_emb.npy"
REF_H5AD = "data/reference/mc38_immune_human.h5ad"
REF_EMB_NPY = "data/reference/mc38_immune_emb.npy"
REF_LABEL_NPY = "data/reference/mc38_immune_labels.npy"
MODEL_DIR = "data/models/scGPT_human"
OUT_H5AD = "data/laco_exp1_mc38_annotated.h5ad"
OUT_UMAP = "data/laco_exp1_mc38_umap.png"
OUT_CSV = "data/laco_exp1_mc38_annotation.csv"


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def stratified_subset(adata, n, label_col, seed=42):
    if n >= adata.n_obs:
        return adata
    rng = np.random.default_rng(seed)
    frac = n / adata.n_obs
    keep = []
    for _, grp in adata.obs.groupby(label_col, observed=True).groups.items():
        m = min(len(grp), max(2, int(len(grp) * frac)))
        keep.extend(rng.choice(grp, m, replace=False).tolist())
    return adata[keep].copy()


def embed(adata, batch_size):
    from scgpt.tasks.cell_emb import embed_data
    out = embed_data(
        adata,
        model_dir=MODEL_DIR,
        gene_col="index",
        batch_size=batch_size,
        device="cpu",
        use_fast_transformer=False,
        return_new_adata=False,
    )
    return np.asarray(out.obsm["X_scGPT"], dtype=np.float32)


def log1p_cpm(X):
    X = X if sp.issparse(X) else sp.csr_matrix(X)
    X = X.astype(np.float32)
    lib = np.asarray(X.sum(1)).ravel()
    lib[lib == 0] = 1
    return np.log1p(X.multiply(1e4 / lib[:, None])).toarray()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", type=int, default=5000)
    ap.add_argument("--batch-size", type=int, default=512)
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--skip-umap", action="store_true")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    t0 = time.time()

    log("[1/5] 载入查询 + 已落盘嵌入 ...")
    query = ad.read_h5ad(QUERY_H5AD)
    query_emb = np.load(QUERY_EMB_NPY)
    assert query_emb.shape[0] == query.n_obs
    log(f"  查询 {query.n_obs} x {query.n_vars}, 嵌入 {query_emb.shape}")

    if args.resume and os.path.exists(REF_EMB_NPY):
        ref_emb = np.load(REF_EMB_NPY)
        ref_labels = np.load(REF_LABEL_NPY, allow_pickle=True)
        log(f"[2/5] 复用参考嵌入 {ref_emb.shape}, {len(np.unique(ref_labels))} 类")
    else:
        log(f"[2/5] 载入 MC38 参考 + 分层子采样 {args.ref} ...")
        ref = ad.read_h5ad(REF_H5AD)
        ref.obs_names_make_unique()
        ref = stratified_subset(ref, args.ref, "cell_type", seed=0)
        log(f"  参考子采样 {ref.n_obs} 细胞:")
        for ct, n in ref.obs["cell_type"].value_counts().items():
            log(f"    {ct:16s} {n}")
        log(f"  嵌入参考 (batch={args.batch_size}, CPU) ...")
        ref_emb = embed(ref, args.batch_size)
        ref_labels = np.asarray(ref.obs["cell_type"])
        np.save(REF_EMB_NPY, ref_emb)
        np.save(REF_LABEL_NPY, ref_labels)
        log(f"  参考嵌入 {ref_emb.shape} 已落盘")

    log(f"[3/5] kNN 注释 (k={args.k}, cosine) ...")
    knn = KNeighborsClassifier(n_neighbors=min(args.k, len(ref_emb)), metric="cosine")
    knn.fit(ref_emb, ref_labels)
    query.obs["scgpt_pred"] = knn.predict(query_emb)
    vc = query.obs["scgpt_pred"].value_counts()
    log("  注释分布:")
    for ct, n in vc.items():
        log(f"    {ct:16s} {n:6d} ({n/query.n_obs*100:.1f}%)")

    # ---- 4. 事后补 CD4 helper（参考无 CD4 helper）----
    log("[4/5] 事后补 CD4 helper (参考无 CD4) ...")
    Xn = log1p_cpm(query.X)
    gi = {g: i for i, g in enumerate(query.var_names)}
    cd4 = Xn[:, gi["CD4"]]
    cd8a = Xn[:, gi["CD8A"]]
    cd8b = Xn[:, gi["CD8B"]]
    foxp3 = Xn[:, gi["FOXP3"]] if "FOXP3" in gi else np.zeros(query.n_obs)
    thr = 0.5
    pred = query.obs["scgpt_pred"].astype(str)
    is_t = pred.isin(["CD8 T cell", "Treg", "gdT cell"]).values
    cd8pos = (cd8a > thr) | (cd8b > thr)
    cd4pos = cd4 > thr
    refined = pred.copy()
    refined[is_t & (~cd8pos) & cd4pos & (foxp3 <= thr)] = "CD4 T cell"
    query.obs["cell_type_final"] = refined
    log("  T 系拆分后分布:")
    for ct, n in query.obs.loc[is_t, "cell_type_final"].value_counts().items():
        log(f"    {ct:24s} {n}")

    if not args.skip_umap:
        log("[5/5] UMAP + 出图 ...")
        query.obsm["X_scGPT"] = query_emb
        sc.pp.neighbors(query, use_rep="X_scGPT", n_neighbors=30)
        sc.tl.umap(query, min_dist=0.3)
        sc.tl.leiden(query, resolution=1.0)
        fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
        sc.pl.umap(query, color="cell_type_final", ax=axes[0], show=False,
                   title="MC38 ref annotation", legend_loc="right margin", frameon=False)
        sc.pl.umap(query, color="group", ax=axes[1], show=False,
                   title="Group (N/C/LC)", frameon=False)
        sc.pl.umap(query, color="scgpt_pred", ax=axes[2], show=False,
                   title="raw MC38 label", legend_loc="right margin", frameon=False)
        fig.tight_layout()
        fig.savefig(OUT_UMAP, dpi=150, bbox_inches="tight")
        plt.close(fig)
        log(f"  UMAP 已保存: {OUT_UMAP}")

    query.write_h5ad(OUT_H5AD)
    cols = ["group", "scgpt_pred", "cell_type_final"] + (["leiden"] if "leiden" in query.obs else [])
    query.obs[cols].to_csv(OUT_CSV)
    log(f"  注释 h5ad: {OUT_H5AD}")
    log(f"  注释 CSV: {OUT_CSV}")
    log(f"总耗时: {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
