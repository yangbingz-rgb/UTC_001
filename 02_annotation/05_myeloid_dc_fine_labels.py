"""
Task2+3：用 ImmGen 细标签做巨噬/DC/单核的亚型拆解 + 验证单核/DC 的 marker 是否准确。

方法：
1. 读 SingleR fine 标签（laco_exp1_singler_annotation.csv）
2. 对 Macrophage / DC / Monocyte 三大类，列出 ImmGen 细标签分布
3. 用鼠基因 log1p-CPM 算每个细标签的经典 marker 均值，验证标注是否站得住
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

sc.settings.verbosity = 0

# 鼠基因 log1p-CPM（X 已是 log1p-CPM）
mouse = ad.read_h5ad("data/laco_exp1_merged.h5ad")
ann = pd.read_csv("data/laco_exp1_singler_annotation.csv")

# 对齐（按位置）
assert len(ann) == mouse.n_obs
lab_fine = ann["singler_fine"].astype(str).values
lab_simple = ann["singler_simple"].astype(str).values
grp = ann["group"].astype(str).values

X = mouse.X
if sp.issparse(X):
    X = X.tocsr()
gi = {g: i for i, g in enumerate(mouse.var_names)}

# marker 面板
MARKERS = {
    "Monocyte": ["Ly6c2", "Ccr2", "Fn1", "Plac8", "S100a4", "Cd14", "Ms4a4c", "Cx3cr1", "Ace", "Nr4a1", "Klf2"],
    "DC": ["Itgax", "Flt3", "Zbtb46", "H2-Aa", "H2-Ab1", "Ccr7", "Xcr1", "Clec9a", "Cd209a", "Cd74", "Fscn1", "Cacnb3"],
    "pDC": ["Siglech", "Bst2", "Irf7", "Tcf4", "Ccr9"],
    "Macrophage": ["Adgre1", "Cd68", "Csf1r", "C1qa", "C1qb", "C1qc", "Mrc1", "Cd163", "Apoe", "Maf", "Fcgr1", "Lyz2", "Folr2", "Spp1"],
}


def mean_expr(mask):
    idx = np.where(mask)[0]
    if len(idx) == 0:
        return {}
    sub = X[idx]
    m = np.asarray(sub.mean(axis=0)).ravel()
    return m


def panel_mean(mask, genes):
    vals = {}
    for g in genes:
        if g in gi:
            col = X[:, gi[g]]
            vals[g] = float(np.asarray(col[mask].mean()) if mask.sum() > 0 else 0.0)
    return vals


# ---- 1. 三大类的细标签分布 ----
print("=" * 80)
print("Task2: 巨噬/DC/单核 的 ImmGen 细标签分布（全样本）")
print("=" * 80)
for simple in ["Macrophage", "DC", "Monocyte"]:
    mask = lab_simple == simple
    print(f"\n### {simple} (n={mask.sum()}) 细标签:")
    fine_sub = pd.Series(lab_fine[mask]).value_counts()
    for k, v in fine_sub.items():
        print(f"    {k:45s} {v:6d} ({v/mask.sum()*100:.1f}%)")

# ---- 2. 三大类的经典 marker 均值（验证标注）----
print("\n" + "=" * 80)
print("Task3: marker 验证（三大类的经典 marker 均值 log1p-CPM）")
print("=" * 80)
for simple, gs in [("Macrophage", MARKERS["Macrophage"]), ("Monocyte", MARKERS["Monocyte"]), ("DC", MARKERS["DC"]), ("pDC", MARKERS["pDC"])]:
    mask = lab_simple == simple
    if mask.sum() == 0:
        print(f"\n{simple}: 无细胞")
        continue
    vals = panel_mean(mask, gs)
    print(f"\n{simple} (n={mask.sum()}):")
    print("    " + "  ".join(f"{g}={vals[g]:.2f}" for g in gs if g in vals))

# ---- 3. 具体验证：单核 cells 是否 Ly6c2/Ccr2 高？DC 是否 Itgax/Flt3/Zbtb46 高？----
print("\n" + "=" * 80)
print("Task3 重点：单核/DC 判别 marker 的阳性率（>0.5）")
print("=" * 80)
for simple, gs in [("Monocyte", ["Ly6c2", "Ccr2", "Fn1", "Plac8"]), ("DC", ["Itgax", "Flt3", "Zbtb46", "H2-Aa"])]:
    mask = lab_simple == simple
    print(f"\n{simple} (n={mask.sum()}):")
    for g in gs:
        if g in gi:
            col = np.asarray(X[:, gi[g]][mask])
            print(f"    {g:10s} 阳性率 {(col > 0.5).mean()*100:.1f}%  均值 {col.mean():.2f}")

# ---- 4. 细标签 × 组别（LC 里哪些亚型富集）----
print("\n" + "=" * 80)
print("巨噬/DC 细标签 × 组别 (LC 组 top15，看 LACO-CAR-T 富集哪些亚型)")
print("=" * 80)
for simple in ["Macrophage", "DC"]:
    mask = lab_simple == simple
    sub = pd.DataFrame({"fine": lab_fine[mask], "group": grp[mask]})
    print(f"\n### {simple} 细标签 × 组别 (细胞数):")
    ct = pd.crosstab(sub["group"], sub["fine"])
    # 按 LC 列排序取 top
    order = ct.loc["LC"].sort_values(ascending=False).index
    print(ct[order].to_string())
