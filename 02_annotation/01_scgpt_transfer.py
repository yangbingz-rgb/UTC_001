"""
LACO_exp1 全量 scGPT 注释 + UMAP（identity 上色）——修复版。

修复：embed_data 必须用【返回值】取 obsm['X_scGPT']（原版读原对象 obsm → KeyError）。
新增：嵌入结果立即落盘为 .npy 检查点，支持 --resume 跳过重复嵌入。

流程：
  1. 载入全量人基因原始计数
  2. scGPT embed 查询（可 resume）→ data/laco_exp1_query_emb.npy
  3. 参考 PBMC 分层子采样 + embed（可 resume）→ data/reference_pbmc_emb.npy + labels
  4. kNN 标签迁移（cosine, k=5）
  5. 在 scGPT 嵌入上算 neighbors + UMAP + Leiden
  6. 出图 + 保存

用法:
  .\.venv\Scripts\python.exe full_annotate_umap.py                 # 全量, batch=512
  .\.venv\Scripts\python.exe full_annotate_umap.py --resume        # 复用已存 npy，不重跑嵌入
  .\.venv\Scripts\python.exe full_annotate_umap.py --cells 100 --ref 100 --skip-umap  # 快速验证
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
from sklearn.neighbors import KNeighborsClassifier

sc.settings.verbosity = 1

HUMAN_H5AD = "data/laco_exp1_human_rawcounts.h5ad"
REF_H5AD = "data/reference/Parse_10K_PBMC_cytokines.h5ad"
MODEL_DIR = "data/models/scGPT_human"
QUERY_EMB_NPY = "data/laco_exp1_query_emb.npy"
REF_EMB_NPY = "data/reference_pbmc_emb.npy"
REF_LABEL_NPY = "data/reference_pbmc_labels.npy"
OUT_H5AD = "data/laco_exp1_full_annotated.h5ad"
OUT_UMAP = "data/laco_exp1_full_umap.png"
OUT_CSV = "data/laco_exp1_full_annotation.csv"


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
    """scGPT embed，返回 (n_cells, 512)。必须用 embed_data 的返回值取 obsm。"""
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, default=0, help="查询子采样数；0=全量")
    ap.add_argument("--ref", type=int, default=3000, help="参考子采样数")
    ap.add_argument("--batch-size", type=int, default=512)
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--skip-umap", action="store_true")
    ap.add_argument("--resume", action="store_true", help="复用已存 npy 嵌入，跳过 embed")
    args = ap.parse_args()

    t0 = time.time()

    # ---- 1. 载入 ----
    log("[1/6] 载入数据 ...")
    query = ad.read_h5ad(HUMAN_H5AD)
    log(f"  全量: {query.n_obs} 细胞 x {query.n_vars} 基因")
    if args.cells > 0 and args.cells < query.n_obs:
        query = stratified_subset(query, args.cells, "group", seed=42)
        log(f"  子采样查询: {query.n_obs} 细胞")

    # ---- 2. 查询嵌入（可 resume）----
    if args.resume and os.path.exists(QUERY_EMB_NPY):
        query_emb = np.load(QUERY_EMB_NPY)
        log(f"[2/6] 复用查询嵌入 {query_emb.shape}")
    else:
        log(f"[2/6] scGPT embed 查询 {query.n_obs} 细胞 (batch_size={args.batch_size}) ...")
        query_emb = embed(query, args.batch_size)
        np.save(QUERY_EMB_NPY, query_emb)
        log(f"  查询嵌入 {query_emb.shape} 已落盘 {QUERY_EMB_NPY}")

    # ---- 3. 参考嵌入（可 resume）----
    if args.resume and os.path.exists(REF_EMB_NPY):
        ref_emb = np.load(REF_EMB_NPY)
        ref_labels = np.load(REF_LABEL_NPY, allow_pickle=True)
        log(f"[3/6] 复用参考嵌入 {ref_emb.shape}, {len(np.unique(ref_labels))} 类")
    else:
        log(f"[3/6] 参考分层子采样 {args.ref} + embed ...")
        ref = ad.read_h5ad(REF_H5AD)
        ref = stratified_subset(ref, args.ref, "cell_type", seed=0)
        ref_emb = embed(ref, args.batch_size)
        ref_labels = np.asarray(ref.obs["cell_type"])
        np.save(REF_EMB_NPY, ref_emb)
        np.save(REF_LABEL_NPY, ref_labels)
        log(f"  参考嵌入 {ref_emb.shape} 已落盘")

    # ---- 4. kNN 注释 ----
    log(f"[4/6] kNN 注释 (k={args.k}, cosine) ...")
    knn = KNeighborsClassifier(n_neighbors=min(args.k, len(ref_emb)), metric="cosine")
    knn.fit(ref_emb, ref_labels)
    query.obs["scgpt_pred"] = knn.predict(query_emb)
    vc = query.obs["scgpt_pred"].value_counts()
    log("  注释分布:")
    for ct, n in vc.items():
        log(f"    {ct:28s} {n:6d} ({n/query.n_obs*100:.1f}%)")

    # ---- 5. UMAP ----
    if not args.skip_umap:
        log("[5/6] 在 scGPT 嵌入上算 neighbors + UMAP ...")
        query.obsm["X_scGPT"] = query_emb  # 用已算好的嵌入
        sc.pp.neighbors(query, use_rep="X_scGPT", n_neighbors=30)
        sc.tl.umap(query, min_dist=0.3)
        sc.tl.leiden(query, resolution=1.0)
        log("  UMAP 完成")
        log("[6/6] 出图 ...")
        fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
        sc.pl.umap(query, color="scgpt_pred", ax=axes[0], show=False,
                   title="scGPT annotation", legend_loc="right margin", frameon=False)
        sc.pl.umap(query, color="group", ax=axes[1], show=False,
                   title="Group (N/C/LC)", frameon=False)
        sc.pl.umap(query, color="leiden", ax=axes[2], show=False,
                   title="Leiden (scGPT space)", frameon=False)
        fig.tight_layout()
        fig.savefig(OUT_UMAP, dpi=150, bbox_inches="tight")
        plt.close(fig)
        log(f"  UMAP 已保存: {OUT_UMAP}")
    else:
        log("[5/6] 跳过 UMAP")
        log("[6/6] 保存")

    # ---- 保存 ----
    query.write_h5ad(OUT_H5AD)
    cols = ["group", "scgpt_pred"] + (["leiden"] if "leiden" in query.obs else [])
    query.obs[cols].to_csv(OUT_CSV)
    log(f"  注释 h5ad: {OUT_H5AD}")
    log(f"  注释 CSV: {OUT_CSV}")
    log(f"总耗时: {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
