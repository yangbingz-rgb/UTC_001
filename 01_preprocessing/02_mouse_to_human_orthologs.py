"""把 LACO 小鼠数据转换成人类同源基因名，供 scGPT_human 使用。

策略：
1. 读 Ensembl BioMart 同源表，建 mouse->human 映射：
   - 优先 one2one（无歧义）
   - 其次 one2many（用"主同源"人基因，如 Lyz2->LYZ）
   - 跳过 many2many
2. 对 LACO 基因改名；多个鼠基因映射到同一个人基因时，表达量求和（如 Lyz1+Lyz2 -> LYZ）
3. 丢弃无法映射的基因，保存新 h5ad

输出: data/laco_exp1_human.h5ad
"""
import time

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

t0 = time.time()

# ---- 1. 建映射 ----
m2h = {}
m2h_type = {}
for ln in open("data/mouse_human_orthologs.tsv", encoding="utf-8"):
    p = ln.rstrip("\n").split("\t")
    if len(p) < 3 or not p[1]:
        continue
    m, h, typ = p[0], p[1], p[2]
    if typ == "ortholog_one2one":
        if m not in m2h:
            m2h[m] = h
            m2h_type[m] = "ortholog_one2one"
    elif typ == "ortholog_one2many":
        if m not in m2h:
            m2h[m] = h
            m2h_type[m] = "ortholog_one2many"

n1 = sum(1 for v in m2h_type.values() if v == "ortholog_one2one")
n2 = sum(1 for v in m2h_type.values() if v == "ortholog_one2many")
print(f"映射表: {len(m2h)} 鼠基因 (one2one {n1} / one2many {n2})", flush=True)

# ---- 2. 读 LACO ----
print("读取 LACO 数据 ...", flush=True)
a = ad.read_h5ad("data/laco_exp1_merged.h5ad")
X = a.X
is_sparse = sp.issparse(X)
print(f"  {a.n_obs} x {a.n_vars}, sparse={is_sparse}", flush=True)

# ---- 3. 构建列映射 old -> new ----
mouse_genes = list(a.var_names)
human_order = []
human_index = {}
old2new = {}
for j, mg in enumerate(mouse_genes):
    hg = m2h.get(mg)
    if hg is None:
        continue
    if hg not in human_index:
        human_index[hg] = len(human_order)
        human_order.append(hg)
    old2new[j] = human_index[hg]

n_new = len(human_order)
print(f"  保留 {len(old2new)}/{a.n_vars} 鼠基因 -> {n_new} 人基因", flush=True)

# ---- 4. 聚合矩阵 X @ A ----
rows_A = list(old2new.keys())
cols_A = list(old2new.values())
A = sp.csr_matrix(
    (np.ones(len(rows_A), dtype=np.int8), (rows_A, cols_A)),
    shape=(a.n_vars, n_new),
)
Xc = X if is_sparse else sp.csr_matrix(X)
X2 = Xc @ A

# ---- 5. 构造新 AnnData ----
new_a = ad.AnnData(
    X=X2.tocsr(),
    obs=a.obs.copy(),
    var=pd.DataFrame(index=human_order),
)
print(f"  转换后: {new_a.n_obs} x {new_a.n_vars}", flush=True)
for g in ["CD3D", "LYZ", "CD8A", "MS4A1", "NKG7", "FOXP3"]:
    print(f"    {g}: {'有' if g in new_a.var_names else '无'}", flush=True)

# ---- 6. 保存 ----
out = "data/laco_exp1_human.h5ad"
new_a.write(out)
print(f"已保存: {out}", flush=True)
print(f"总耗时: {time.time()-t0:.1f}s", flush=True)
