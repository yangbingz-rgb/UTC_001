"""
把 TCR（10x VDJ）clonotype 映射到 T 细胞。

读每个分组（N/C/LC）的 filtered_contig_annotations.csv，提取每细胞的
clonotype_id + TRB/TRA 链（V/J 基因、CDR3），按 barcode 匹配回 GEX 细胞，
加到注释后的 AnnData 上（obs 增加 tcr_clonotype / TRBV / TRBJ / TRB_CDR3 /
TRAV / TRAJ / TRA_CDR3 / has_tcr），并出 clonotype 统计。
"""
import os
import time

import anndata as ad
import numpy as np
import pandas as pd

t0 = time.time()

VDJ_DIR = r"C:\RNA seq projects\LACO_exp1"
GROUPS = ["N", "C", "LC"]

ANNOTATED = "data/laco_exp1_singler_annotated.h5ad"   # 已有 SingleR 标签
OUT_H5AD = "data/laco_exp1_tcr_annotated.h5ad"
OUT_CSV = "data/laco_exp1_tcr_summary.csv"


def read_vdj(group):
    """读一个分组的 VDJ，返回 barcode -> TCR 信息 dict。"""
    fa = os.path.join(VDJ_DIR, group, "vdj_t", "filtered_contig_annotations.csv")
    df = pd.read_csv(fa, usecols=["barcode", "is_cell", "high_confidence", "productive",
                                   "chain", "v_gene", "j_gene", "cdr3", "umis",
                                   "raw_clonotype_id"])
    df = df[(df["is_cell"] == True) & (df["productive"] == True)].copy()
    df = df[df["high_confidence"] == True] if "high_confidence" in df.columns else df
    df = df.sort_values("umis", ascending=False)  # 取 umis 最高的链

    tcr = {}
    for bc, g in df.groupby("barcode"):
        entry = {"clonotype": g["raw_clonotype_id"].iloc[0]}
        trb = g[g["chain"] == "TRB"]
        tra = g[g["chain"] == "TRA"]
        if len(trb):
            entry["TRBV"] = trb["v_gene"].iloc[0]
            entry["TRBJ"] = trb["j_gene"].iloc[0]
            entry["TRB_CDR3"] = trb["cdr3"].iloc[0]
        if len(tra):
            entry["TRAV"] = tra["v_gene"].iloc[0]
            entry["TRAJ"] = tra["j_gene"].iloc[0]
            entry["TRA_CDR3"] = tra["cdr3"].iloc[0]
        tcr[bc] = entry
    return tcr


# ---- 1. 读三组 VDJ ----
all_tcr = {}
n_cells_vdj = {}
for g in GROUPS:
    t = read_vdj(g)
    all_tcr[g] = t
    n_cells_vdj[g] = len(t)
    print(f"{g}: VDJ 细胞 {len(t)}", flush=True)
print(f"VDJ 细胞总数: {sum(n_cells_vdj.values())}", flush=True)

# ---- 2. 载入注释数据 + 匹配 ----
a = ad.read_h5ad(ANNOTATED)
print(f"\nGEX 细胞: {a.n_obs}", flush=True)

# GEX barcode 是 "{barcode}-1-{group}"，VDJ 是 "{barcode}-1"；按 rsplit 匹配
group = a.obs["group"].astype(str).values
base_bc = np.array([bc.rsplit("-", 1)[0] for bc in a.obs_names])  # 去掉 -group

has_tcr = np.zeros(a.n_obs, dtype=bool)
clonotype = np.full(a.n_obs, "", dtype=object)
trbv = np.full(a.n_obs, "", dtype=object); trbj = np.full(a.n_obs, "", dtype=object)
trb_cdr3 = np.full(a.n_obs, "", dtype=object)
trav = np.full(a.n_obs, "", dtype=object); traj = np.full(a.n_obs, "", dtype=object)
tra_cdr3 = np.full(a.n_obs, "", dtype=object)

for i in range(a.n_obs):
    g = group[i]
    e = all_tcr.get(g, {}).get(base_bc[i])
    if e:
        has_tcr[i] = True
        # clonotype_id 是每组内重新编号的（N/C/LC 的 clonotype1 不是同一个克隆），加组前缀区分；
        # 跨组追踪同一克隆用 TRB_CDR3（氨基酸序列才是真正的克隆身份）
        clonotype[i] = f"{g}_{e['clonotype']}"
        trbv[i] = e.get("TRBV", ""); trbj[i] = e.get("TRBJ", "")
        trb_cdr3[i] = e.get("TRB_CDR3", "")
        trav[i] = e.get("TRAV", ""); traj[i] = e.get("TRAJ", "")
        tra_cdr3[i] = e.get("TRA_CDR3", "")

a.obs["has_tcr"] = has_tcr
a.obs["tcr_clonotype"] = clonotype
a.obs["TRBV"] = trbv; a.obs["TRBJ"] = trbj; a.obs["TRB_CDR3"] = trb_cdr3
a.obs["TRAV"] = trav; a.obs["TRAJ"] = traj; a.obs["TRA_CDR3"] = tra_cdr3

n_tcr = int(has_tcr.sum())
print(f"匹配到 TCR 的细胞: {n_tcr} ({n_tcr/a.n_obs*100:.1f}%)", flush=True)

# ---- 3. 统计 ----
print("\n=== T 系各类的 TCR 匹配率 ===", flush=True)
t_types = ["CD8 T", "CD4 T", "Treg", "NKT", "NK", "ILC", "gdT"]
simple = a.obs["singler_simple"].astype(str).values
for ct in t_types:
    m = simple == ct
    if m.sum() == 0:
        continue
    print(f"  {ct:10s} n={m.sum():6d}  有TCR {(has_tcr[m]).sum():6d} ({(has_tcr[m]).mean()*100:.1f}%)", flush=True)

# clonotype 统计（有 TCR 的细胞里）
print("\n=== clonotype 统计（有 TCR 的细胞）===", flush=True)
tcr_cells = a.obs[has_tcr]
n_clono = tcr_cells["tcr_clonotype"].nunique()
print(f"  有 TCR 细胞 {len(tcr_cells)}，唯一 clonotype {n_clono}", flush=True)
# 频率 top10（跨组）
top = tcr_cells["tcr_clonotype"].value_counts().head(10)
print("  clonotype 频率 top10:")
for k, v in top.items():
    print(f"    {k:20s} {v}")

# 按组 clonotype 数 / 克隆扩增
print("\n=== 各组 clonotype 数 + 扩增克隆 ===", flush=True)
rows = []
for g in GROUPS:
    sub = tcr_cells[tcr_cells["group"] == g]
    n = len(sub)
    n_cl = sub["tcr_clonotype"].nunique() if n else 0
    # 扩增克隆（频率 >=2）
    vc = sub["tcr_clonotype"].value_counts()
    n_exp = (vc >= 2).sum()
    n_exp_cells = vc[vc >= 2].sum()
    print(f"  {g}: 有TCR {n}, 唯一克隆 {n_cl}, 扩增克隆(≥2) {n_exp} (占细胞 {n_exp_cells/n*100 if n else 0:.1f}%)", flush=True)
    rows.append({"group": g, "n_tcr_cells": n, "n_clonotypes": n_cl,
                 "n_expanded_clones": n_exp, "n_expanded_cells": n_exp_cells})

# ---- 4. 保存 ----
a.write_h5ad(OUT_H5AD)
tcr_cols = ["group", "singler_simple", "singler_main", "has_tcr", "tcr_clonotype",
            "TRBV", "TRBJ", "TRB_CDR3", "TRAV", "TRAJ", "TRA_CDR3"]
a.obs[tcr_cols].to_csv("data/laco_exp1_tcr_annotation.csv")
pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
print(f"\n已保存: {OUT_H5AD}")
print(f"  data/laco_exp1_tcr_annotation.csv")
print(f"  {OUT_CSV}")
print(f"总耗时 {time.time()-t0:.1f}s")
