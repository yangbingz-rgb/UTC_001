"""LACO_exp1 三组（N / C / LC）真实单细胞数据跑通脚本。

流程：加载 3 组 10x 矩阵 → 合并（加组标签）→ 质控 → 归一化 → HVG
     → PCA → 近邻 → UMAP → Leiden 聚类 → 差异基因。
结果保存到 data/laco_exp1_merged.h5ad
"""
from pathlib import Path

import anndata as ad
import scanpy as sc

from biomn.tools import sc_analysis

BASE = Path(r"C:\RNA seq projects\LACO_exp1")
GROUPS = ["N", "C", "LC"]
OUT = Path("data") / "laco_exp1_merged.h5ad"

sc.settings.verbosity = 1

# 1. 加载三组
adatas = {}
for g in GROUPS:
    m = BASE / g / "sample_filtered_feature_bc_matrix"
    a = sc.read_10x_mtx(m, var_names="gene_symbols")
    a.var_names_make_unique()
    adatas[g] = a
    print(f"[load] {g}: {a.shape[0]} cells x {a.shape[1]} genes")

# 2. 合并（加 group 标签，barcode 去重）
adata = ad.concat(adatas.values(), label="group", keys=GROUPS, index_unique="-")
print(f"[merge] total: {adata.shape[0]} cells x {adata.shape[1]} genes")
print("[merge] cells per group:", adata.obs["group"].value_counts().to_dict())

# 3. 质控
adata, qc = sc_analysis.qc_filter(adata, min_genes=200, min_cells=3, pct_mt=20.0)
print("[qc]", qc)

# 4. 归一化 + log1p + 高变基因
adata, norm = sc_analysis.normalize_log1p(adata)
print("[norm]", norm)

# 5. PCA → 近邻 → UMAP → Leiden 聚类
adata, _ = sc_analysis.pca(adata, n_comps=30)
adata, _ = sc_analysis.neighbors_umap(adata, n_neighbors=15, n_pcs=30)
adata, clu = sc_analysis.cluster_leiden(adata, resolution=1.0)
print("[cluster]", clu)

# 6. 各组细胞数（QC 后）
print("[final] cells per group:", adata.obs["group"].value_counts().to_dict())

# 7. 差异表达标记基因（前几个簇）
markers = sc_analysis.rank_markers(adata, groupby="leiden", n_genes=10)
print("[markers] top genes per cluster (first 6):")
for k, v in list(markers["markers"].items())[:6]:
    print(f"  cluster {k}: {', '.join(v[:5])}")

# 8. 保存
OUT.parent.mkdir(parents=True, exist_ok=True)
adata.write_h5ad(OUT)
print(f"[save] {OUT}")
print("DONE")
