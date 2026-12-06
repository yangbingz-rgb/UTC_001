"""
跨组克隆追踪（TRB_CDR3 为克隆身份）+ 克隆扩增可视化。

1. 用 TRB_CDR3(AA) 定义克隆，看同一克隆在 N/C/LC 的分布
2. LC 特有 / LC 富集的扩增克隆（候选 CAR-T 或 LC 特异肿瘤反应性克隆）
3. 各 T 亚型的克隆扩增度
4. top 克隆 UMAP 标注
"""
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

sc.settings.verbosity = 0

a = ad.read_h5ad("data/laco_exp1_tcr_annotated.h5ad")
o = a.obs

# ---- 克隆身份 = TRB_CDR3（空则退回 TRA_CDR3）----
tcr = o[o.has_tcr].copy()
tcr["clone"] = tcr["TRB_CDR3"].astype(str)
tcr.loc[tcr["clone"] == "", "clone"] = tcr.loc[tcr["clone"] == "", "TRA_CDR3"].astype(str)
tcr = tcr[tcr["clone"] != ""]
print(f"有 CDR3 的 TCR 细胞: {len(tcr)}", flush=True)

# ---- 1. 跨组克隆矩阵 ----
ct = pd.crosstab(tcr["clone"], tcr["group"])
n_clones = len(ct)
shared_2 = ((ct > 0).sum(axis=1) >= 2).sum()
shared_3 = ((ct > 0).sum(axis=1) == 3).sum()
print(f"\n唯一克隆(CDR3): {n_clones}")
print(f"  在 >=2 组出现的共享克隆: {shared_2}")
print(f"  在 3 组都出现的克隆: {shared_3}")

# ---- 2. top 克隆的跨组分布 ----
print("\n=== 频率 top15 克隆的跨组分布 ===")
top = tcr["clone"].value_counts().head(15)
top_df = ct.loc[top.index].copy()
top_df["total"] = top_df.sum(axis=1)
# 附带该克隆的主要细胞类型
for clone in top.index:
    sub = tcr[tcr["clone"] == clone]
    main_ct = sub["singler_simple"].value_counts().idxmax()
    top_df.loc[clone, "主要类型"] = main_ct
print(top_df[["N", "C", "LC", "total", "主要类型"]].to_string())

# ---- 3. LC 特有 / LC 富集克隆 ----
print("\n=== LC 特有的扩增克隆（候选 CAR-T/LC 特异响应）===")
lc_only = ct[(ct["LC"] > 0) & (ct["N"] == 0) & (ct["C"] == 0)].copy()
lc_only = lc_only.sort_values("LC", ascending=False)
print(f"  LC 特有克隆数: {len(lc_only)}")
if len(lc_only):
    print(lc_only.head(10).to_string())

print("\n=== LC 富集克隆（LC 大小 / max(N,C) >= 3）===")
ct2 = ct.copy()
ct2["max_NC"] = ct2[["N", "C"]].max(axis=1).replace(0, 1)
lc_enrich = ct2[(ct2["LC"] >= 3) & (ct2["LC"] / ct2["max_NC"] >= 3)].sort_values("LC", ascending=False)
print(f"  LC 富集克隆数: {len(lc_enrich)}")
if len(lc_enrich):
    print(lc_enrich.head(10).to_string())

# ---- 4. 各 T 亚型克隆扩增度 ----
print("\n=== 各 T 亚型克隆扩增度 ===")
t_types = ["CD8 T", "CD4 T", "Treg", "NKT", "gdT", "ILC"]
rows = []
for ct_name in t_types:
    s = tcr[tcr["singler_simple"] == ct_name]
    if len(s) == 0:
        continue
    vc = s["clone"].value_counts()
    n1 = (vc == 1).sum()
    n_ge2 = (vc >= 2).sum()
    n_ge5 = (vc >= 5).sum()
    frac_exp = (vc[vc >= 2].sum()) / len(s) * 100
    rows.append({"subtype": ct_name, "n_cells": len(s), "n_clones": len(vc),
                 "clones_size1": n1, "clones_2-4": n_ge2 - n_ge5, "clones_ge5": n_ge5,
                 "expanded_cell_frac": frac_exp})
df_exp = pd.DataFrame(rows)
print(df_exp.to_string(index=False))

# ---- 5. 可视化 ----
# (a) 各 T 亚型克隆扩增度堆叠柱状图（细胞按克隆大小分层）
fig, ax = plt.subplots(1, 1, figsize=(7, 4.5))
bins = {"1 (unique)": 0, "2-4": 0, "5-19": 0, ">=20": 0}
labels = []
stack = {k: [] for k in bins}
for ct_name in t_types:
    s = tcr[tcr["singler_simple"] == ct_name]
    if len(s) == 0:
        continue
    labels.append(ct_name)
    vc = s["clone"].value_counts()
    for k in bins:
        if k == "1 (unique)":
            v = (vc == 1).sum()
        elif k == "2-4":
            v = ((vc >= 2) & (vc <= 4)).sum()
        elif k == "5-19":
            v = ((vc >= 5) & (vc <= 19)).sum()
        else:
            v = (vc >= 20).sum()
        stack[k].append(v)
colors = ["#cccccc", "#a6cee3", "#1f78b4", "#b2182b"]
bottom = np.zeros(len(labels))
for i, (k, col) in enumerate(zip(bins.keys(), colors)):
    ax.bar(labels, stack[k], bottom=bottom, color=col, label=k)
    bottom += np.array(stack[k])
ax.set_ylabel("克隆数")
ax.set_title("各 T 亚型的克隆大小分布")
ax.legend(title="克隆大小(细胞数)", frameon=False)
for t in ax.get_xticklabels():
    t.set_rotation(30)
fig.tight_layout()
fig.savefig("data/laco_exp1_clonotype_dist.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print("\n已保存 data/laco_exp1_clonotype_dist.png")

# (b) UMAP：top 克隆标注
if "X_scGPT" in a.obsm:
    sc.pp.neighbors(a, use_rep="X_scGPT", n_neighbors=30)
    sc.tl.umap(a, min_dist=0.3)
    top5 = top.index[:5].tolist()
    a.obs["top_clone"] = "other"
    a.obs.loc[a.obs["has_tcr"], "top_clone"] = "no_TCR"
    for i, cl in enumerate(top5):
        mask = o["has_tcr"] & (o["TRB_CDR3"].astype(str) == cl)
        a.obs.loc[mask, "top_clone"] = f"#{i+1} {cl[:16]}"
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
    sc.pl.umap(a, color="top_clone", ax=axes[0], show=False, title="Top 5 clones",
               legend_loc="right margin", frameon=False)
    sc.pl.umap(a, color="singler_simple", ax=axes[1], show=False, title="Cell type",
               legend_loc="right margin", frameon=False)
    sc.pl.umap(a, color="group", ax=axes[2], show=False, title="Group (N/C/LC)", frameon=False)
    fig.tight_layout()
    fig.savefig("data/laco_exp1_topclone_umap.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("已保存 data/laco_exp1_topclone_umap.png")

df_exp.to_csv("data/laco_exp1_clonotype_expansion.csv", index=False)
print("\n已保存 data/laco_exp1_clonotype_expansion.csv")
