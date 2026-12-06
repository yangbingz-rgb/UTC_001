"""把 SingleR+ImmGen 标签贴回 LACO，出 UMAP 对比图。"""
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

sc.settings.verbosity = 1

a = ad.read_h5ad("data/laco_exp1_mc38_annotated.h5ad")  # 有 X_scGPT + group + 我的注释
main = pd.read_csv("R_analysis/singler_main.csv")
fine = pd.read_csv("R_analysis/singler_fine.csv")

# 对齐（按位置，barcode 后缀不同但顺序一致）
assert len(main) == a.n_obs and len(fine) == a.n_obs
a.obs["singler_main"] = main["label"].values
a.obs["singler_fine"] = fine["label"].values

# 简化细标签为干净大类
def simplify(x):
    x = str(x)
    if x.startswith("T cells (T.CD8") or "8EFF" in x or "8MEM" in x:
        return "CD8 T"
    if x.startswith("T cells (T.CD4"):
        return "CD4 T"
    if "Treg" in x:
        return "Treg"
    if x.startswith("NKT"):
        return "NKT"
    if x.startswith("NK cells"):
        return "NK"
    if x.startswith("ILC"):
        return "ILC"
    if x.startswith("Tgd"):
        return "gdT"
    if x.startswith("Macrophages"):
        return "Macrophage"
    if x.startswith("Monocytes"):
        return "Monocyte"
    if x.startswith("DC"):
        return "DC"
    if x.startswith("Neutrophils"):
        return "Neutrophil"
    if x.startswith("B cells"):
        return "B cell"
    if x.startswith("Fibroblasts"):
        return "Fibroblast"
    if x.startswith("Endothelial"):
        return "Endothelial"
    if x.startswith("Mast"):
        return "Mast"
    if x.startswith("Eosinophils"):
        return "Eosinophil"
    if x.startswith("Basophils"):
        return "Basophil"
    if x.startswith("Microglia"):
        return "Microglia"
    if x.startswith("Stem cells"):
        return "Stem"
    if x.startswith("Stromal"):
        return "Stromal"
    if x.startswith("Epithelial"):
        return "Epithelial"
    if x.startswith("T cells"):
        return "T (other)"
    return "Other"

a.obs["singler_simple"] = [simplify(x) for x in a.obs["singler_fine"]]

print("=== singler_main 分布 ===\n", a.obs["singler_main"].value_counts().to_string())
print("\n=== singler_simple 分布 ===\n", a.obs["singler_simple"].value_counts().to_string())

# UMAP
fig, axes = plt.subplots(2, 2, figsize=(16, 12))
sc.pl.umap(a, color="singler_main", ax=axes[0][0], show=False,
           title="SingleR+ImmGen (main)", legend_loc="right margin", frameon=False)
sc.pl.umap(a, color="singler_simple", ax=axes[0][1], show=False,
           title="SingleR+ImmGen (simplified)", legend_loc="right margin", frameon=False)
sc.pl.umap(a, color="group", ax=axes[1][0], show=False, title="Group (N/C/LC)", frameon=False)
sc.pl.umap(a, color="cell_type_final", ax=axes[1][1], show=False,
           title="My scGPT (MC38 ref)", legend_loc="right margin", frameon=False)
fig.tight_layout()
fig.savefig("data/laco_exp1_singler_umap.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\n已保存 data/laco_exp1_singler_umap.png")

a.write_h5ad("data/laco_exp1_singler_annotated.h5ad")
a.obs[["group", "singler_main", "singler_simple", "singler_fine", "cell_type_final"]].to_csv(
    "data/laco_exp1_singler_annotation.csv")
print("已保存 singler 注释 h5ad + csv")

# 分组 × singler_simple 占比
print("\n=== 分组 × singler_simple (%) ===\n")
ct = pd.crosstab(a.obs["group"], a.obs["singler_simple"], normalize="index") * 100
print(ct.round(1).to_string())
