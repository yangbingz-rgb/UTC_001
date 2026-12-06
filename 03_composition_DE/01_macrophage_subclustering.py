"""巨噬细胞细分：在 MC38 注释后的 LACO 上，取 Macrophage 子集再聚类 + TAM 亚型 marker 标注。

产物：
  data/laco_exp1_mac_sub.h5ad
  data/laco_exp1_mac_sub_umap.png
  data/laco_exp1_mac_sub.csv
"""
import time

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

sc.settings.verbosity = 1
t0 = time.time()

IN_H5AD = "data/laco_exp1_mc38_annotated.h5ad"
OUT_H5AD = "data/laco_exp1_mac_sub.h5ad"
OUT_UMAP = "data/laco_exp1_mac_sub_umap.png"
OUT_CSV = "data/laco_exp1_mac_sub.csv"

# TAM 亚型 marker（人类基因，因为查询已做人同源映射）
SUBTYPES = {
    "M1-like (NOS2/IL1B)": ["NOS2", "IL1B", "TNF", "IL6", "CXCL9", "CXCL10", "CD86", "CIITA", "CCL5", "IL12B"],
    "SPP1+ TAM": ["SPP1", "VEGFA", "MMP12", "MMP9", "ARG1", "CD63", "APOE", "GPNMB"],
    "C1q+ TAM": ["C1QA", "C1QB", "C1QC", "APOE", "LYVE1", "FOLR2", "MRC1", "CD163", "MAF"],
    "M2-like (MRC1/CD163)": ["MRC1", "CD163", "MSR1", "IL10", "TGFB1", "IL4I1", "SELENOP"],
    "ISG/IFN": ["ISG15", "IFIT1", "IFIT3", "IRF7", "MX1", "STAT1", "IFI44L", "OASL"],
    "Monocyte-derived": ["FCN1", "CCR2", "S100A4", "S100A8", "S100A9", "VCAN", "PLAUR", "LYZ"],
    "Inflammatory chemokine": ["CXCL2", "CXCL3", "CCL3", "CCL4", "IL1A", "CXCL1", "CCL2"],
    "Proliferating": ["MKI67", "TOP2A", "STMN1", "BIRC5", "CDK1", "CENPF"],
}

print("[1/4] 载入 MC38 注释后的 LACO ...", flush=True)
a = ad.read_h5ad(IN_H5AD)
print(f"  总细胞 {a.n_obs}", flush=True)
print("  cell_type_final 分布:")
print(a.obs["cell_type_final"].value_counts().to_string(), flush=True)

mac = a[a.obs["cell_type_final"] == "Macrophage"].copy()
print(f"\n[2/4] Macrophage 子集: {mac.n_obs} 细胞", flush=True)

# 用 X_scGPT 嵌入重新聚类巨噬
if "X_scGPT" not in mac.obsm:
    raise SystemExit("缺少 X_scGPT 嵌入")
sc.pp.neighbors(mac, use_rep="X_scGPT", n_neighbors=20)
sc.tl.umap(mac, min_dist=0.3)
sc.tl.leiden(mac, resolution=0.8)
print(f"  Mac 子簇数: {mac.obs.leiden.nunique()}", flush=True)
print(mac.obs.leiden.value_counts().to_string(), flush=True)

# ---- marker 打分（log1p-CPM）----
print("\n[3/4] TAM 亚型 marker 打分 ...", flush=True)
Xlog = mac.X.copy()
if sp.issparse(Xlog):
    Xlog = Xlog.astype(np.float32)
    lib = np.asarray(Xlog.sum(1)).ravel(); lib[lib == 0] = 1
    Xlog = np.log1p(Xlog.multiply(1e4 / lib[:, None]))
else:
    Xlog = np.log1p(Xlog / Xlog.sum(1, keepdims=True) * 1e4)
Xlog = np.asarray(Xlog.toarray() if sp.issparse(Xlog) else Xlog)

gi = {g: i for i, g in enumerate(mac.var_names)}
panel = sorted(set(g for gs in SUBTYPES.values() for g in gs if g in gi))
Xp = Xlog[:, [gi[g] for g in panel]]
df = pd.DataFrame(Xp, columns=panel, index=mac.obs_names)
df["cluster"] = mac.obs["leiden"].astype(str).values
mean = df.groupby("cluster").mean()
z = (mean - mean.mean(0)) / (mean.std(0) + 1e-9)

valid = {k: [g for g in gs if g in panel] for k, gs in SUBTYPES.items()}
score = pd.DataFrame(index=mean.index)
for k, gs in valid.items():
    score[k] = z[gs].mean(1)
assign = score.idxmax(1)
mac.obs["mac_subtype"] = mac.obs["leiden"].astype(str).map(assign)
mac.obs["mac_leiden"] = mac.obs["leiden"].astype(str)

print("  子簇 -> 亚型:")
for c in score.index:
    top3 = score.loc[c].sort_values(ascending=False).index[:3].tolist()
    n = (mac.obs["leiden"].astype(str) == c).sum()
    print(f"    c{c:>3} ({n:>5}): {assign[c]:28s}  top3={top3}")

print("\n  mac_subtype 分布:")
print(mac.obs["mac_subtype"].value_counts().to_string(), flush=True)

# ---- 出图 ----
print("\n[4/4] UMAP 出图 + 保存 ...", flush=True)
fig, axes = plt.subplots(1, 3, figsize=(19, 5.5))
sc.pl.umap(mac, color="mac_subtype", ax=axes[0], show=False,
           title="Macrophage subtypes", legend_loc="right margin", frameon=False)
sc.pl.umap(mac, color="mac_leiden", ax=axes[1], show=False,
           title="Mac Leiden", frameon=False)
sc.pl.umap(mac, color="group", ax=axes[2], show=False,
           title="Group (N/C/LC)", frameon=False)
fig.tight_layout()
fig.savefig(OUT_UMAP, dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"  UMAP: {OUT_UMAP}", flush=True)

mac.write_h5ad(OUT_H5AD)
cols = ["group", "mac_leiden", "mac_subtype"]
mac.obs[cols].to_csv(OUT_CSV)
print(f"  h5ad: {OUT_H5AD}")
print(f"  csv:  {OUT_CSV}")
print(f"总耗时 {time.time()-t0:.1f}s")
