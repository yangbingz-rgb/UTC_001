"""
用【鼠基因 + 鼠 marker】直接分层注释 LACO（修复 scGPT_human 人同源映射丢失 Klrb1c 导致的 T/NK 混淆）。

关键点：scGPT_human 走人同源映射，Klrb1c(NK1.1)/Ncr1 等鼠特异 marker 丢失或弱化，
导致 CD8 T（细胞毒，Nkg7/Gzma 高）被误判成 NK / gdT。这里直接用鼠基因的
Cd3e/Cd8a/Cd8b1/Ncr1/Klrb1c/Trdc/Foxp3 做分层判断。

产物：
  data/laco_exp1_marker_annotated.h5ad
  data/laco_exp1_marker_annotation.csv
  data/laco_exp1_marker_umap.png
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

a = ad.read_h5ad("data/laco_exp1_merged.h5ad")  # 鼠基因 raw counts

# log1p-CPM
X = a.X.astype(np.float32) if not sp.issparse(a.X) else a.X.astype(np.float32)
lib = np.asarray(X.sum(1)).ravel(); lib[lib == 0] = 1
Xn = np.log1p(X.multiply(1e4 / lib[:, None])).toarray()

gi = {g: i for i, g in enumerate(a.var_names)}
def g(name):
    return Xn[:, gi[name]] if name in gi else np.zeros(a.n_obs)

def above(name, thr=0.5):
    return g(name) > thr

# 关键 marker
cd3e = g("Cd3e"); cd3d = g("Cd3d")
cd8a = g("Cd8a"); cd8b = g("Cd8b1"); cd4 = g("Cd4")
foxp3 = g("Foxp3"); ncr1 = g("Ncr1"); klrb1c = g("Klrb1c")
trdc = g("Trdc"); tcrg = g("Tcrg-C1"); nkg7 = g("Nkg7")
ms4a1 = g("Ms4a1"); cd79a = g("Cd79a"); cd19 = g("Cd19")
s100a8 = g("S100a8"); s100a9 = g("S100a9"); ly6g = g("Ly6g")
kit = g("Kit"); cpa3 = g("Cpa3"); mcpt8 = g("Mcpt8"); fcer = g("Fcer1a")
siglech = g("Siglech"); bst2 = g("Bst2"); irf7 = g("Irf7")
flt3 = g("Flt3"); zbtb = g("Zbtb46"); xcr1 = g("Xcr1"); itgax = g("Itgax"); h2aa = g("H2-Aa")
adgre1 = g("Adgre1"); cd68 = g("Cd68"); c1qa = g("C1qa"); mrc1 = g("Mrc1"); apoe = g("Apoe")
ly6c2 = g("Ly6c2"); ccr2 = g("Ccr2"); fn1 = g("Fn1"); plac8 = g("Plac8")

n = a.n_obs
lab = np.full(n, "Other", dtype=object)

# 分层（先粗后细）
is_b = (ms4a1 > 0.5) | (cd79a > 0.5) | (cd19 > 0.5)
is_neutro = (s100a8 > 1.0) | (s100a9 > 1.0) | (ly6g > 0.5)
is_mast = (kit > 0.5) & ((cpa3 > 0.5) | (mcpt8 > 0.5) | (fcer > 0.5))
is_pdc = (siglech > 0.5) | ((bst2 > 1.0) & (irf7 > 0.5))
is_dc = (flt3 > 0.5) | (zbtb > 0.5) | (xcr1 > 0.5) | ((itgax > 0.5) & (h2aa > 1.0))
is_lymphoid = (cd3e > 0.5) | (cd3d > 0.5) | (ncr1 > 0.5) | (klrb1c > 0.5)
is_mac = (adgre1 > 0.5) | (cd68 > 0.5) | (c1qa > 0.5) | (mrc1 > 0.5) | (apoe > 0.5)
is_mono = (ly6c2 > 0.5) | (ccr2 > 0.5) | (fn1 > 0.5) | (plac8 > 0.5)

lab[is_b] = "B cell"
lab[is_neutro] = "Neutrophil"
lab[is_mast] = "Mast"
lab[is_pdc] = "pDC"
lab[is_dc] = "Dendritic cell"

# 淋巴系细分
lym = is_lymphoid & ~(is_b | is_neutro | is_mast | is_pdc | is_dc)
is_nk = lym & ((ncr1 > 0.5) | (klrb1c > 0.5)) & (cd3e <= 0.5)
is_nkt = lym & ((ncr1 > 0.5) | (klrb1c > 0.5)) & (cd3e > 0.5)
is_gdt = lym & ((trdc > 0.5) | (tcrg > 0.5))
is_treg = lym & (foxp3 > 0.5)
is_cd8 = lym & ((cd8a > 0.5) | (cd8b > 0.5))
is_cd4 = lym & (cd4 > 0.5)

lab[is_nk] = "NK cell"
lab[is_nkt] = "NKT"
lab[is_gdt] = "gdT cell"
lab[is_treg] = "Treg"
lab[is_cd8] = "CD8 T cell"
lab[is_cd4] = "CD4 T cell"
# 剩余淋巴（无明确 CD4/CD8）→ T cell
lab[lym & (lab == "Other")] = "T cell"

# 髓系
mye = (is_mac | is_mono) & ~(is_b | is_neutro | is_mast | is_pdc | is_dc | lym)
lab[mye & is_mac & ~is_mono] = "Macrophage"
lab[mye & is_mono & ~is_mac] = "Monocyte"
# 同时有 mac 和 mono 信号：看谁更强
both = mye & is_mac & is_mono
mac_score = adgre1 + cd68 + c1qa + mrc1 + apoe
mono_score = ly6c2 + ccr2 + fn1 + plac8
lab[both] = np.where(mac_score[both] >= mono_score[both], "Macrophage", "Monocyte")

a.obs["cell_type_marker"] = lab

print("=== marker 分层注释结果 ===")
vc = a.obs["cell_type_marker"].value_counts()
for k, v in vc.items():
    print(f"  {k:18s} {v:6d} ({v/n*100:.1f}%)")

# 分组交叉
print("\n=== 分组 × cell_type (细胞数) ===")
print(pd.crosstab(a.obs["group"], a.obs["cell_type_marker"]).to_string())
print("\n=== 分组 × cell_type (占比%) ===")
ct = pd.crosstab(a.obs["group"], a.obs["cell_type_marker"], normalize="index") * 100
print(ct.round(1).to_string())

# UMAP（用已有 X_scGPT 嵌入，若缺失则跳过）
OUT_H5AD = "data/laco_exp1_marker_annotated.h5ad"
OUT_CSV = "data/laco_exp1_marker_annotation.csv"
OUT_UMAP = "data/laco_exp1_marker_umap.png"
try:
    ann = ad.read_h5ad("data/laco_exp1_mc38_annotated.h5ad")
    if "X_scGPT" in ann.obsm:
        a.obsm["X_scGPT"] = ann.obsm["X_scGPT"].copy()
        sc.pp.neighbors(a, use_rep="X_scGPT", n_neighbors=30)
        sc.tl.umap(a, min_dist=0.3)
        fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
        sc.pl.umap(a, color="cell_type_marker", ax=axes[0], show=False,
                   title="Marker annotation (mouse genes)", legend_loc="right margin", frameon=False)
        sc.pl.umap(a, color="group", ax=axes[1], show=False, title="Group (N/C/LC)", frameon=False)
        sc.pl.umap(a, color="leiden", ax=axes[2], show=False, title="Leiden", frameon=False)
        fig.tight_layout(); fig.savefig(OUT_UMAP, dpi=150, bbox_inches="tight"); plt.close(fig)
        print(f"\nUMAP 已保存: {OUT_UMAP}")
except Exception as e:
    print(f"\nUMAP 跳过: {e}")

a.write_h5ad(OUT_H5AD)
a.obs[["group", "cell_type_marker"]].to_csv(OUT_CSV)
print(f"\n已保存: {OUT_H5AD} / {OUT_CSV}")
print(f"总耗时 {time.time()-t0:.1f}s")
