# -*- coding: utf-8 -*-
"""Group-level summary of the Monocyte->MD->TAM fate chain + MD fate per group."""
import os, numpy as np, pandas as pd
import anndata as ad

OUT = r"C:\Users\ZYB\biomn\data\velocity"
a = ad.read_h5ad(os.path.join(OUT, "myeloid_cellrank.h5ad"))
sub = np.where(pd.isna(a.obs["myeloid_subtype"]), "Mac_unlabeled", a.obs["myeloid_subtype"].astype(str)).copy()
grp = a.obs["group"].astype(str).values
MD = "Monocyte-derived"

# ---- 1. myeloid pool composition per group ----
print("=== 髓系池配比（Myeloid pool 内各亚型占比 %，按组）===")
comp = pd.crosstab(grp, sub, normalize="index") * 100
comp = comp[["Monocyte","Monocyte-derived","M1-like (NOS2/IL1B)","SPP1+ TAM",
             "Inflammatory chemokine","C1q+ TAM","ISG/IFN","Proliferating"]]
print(comp.round(1).to_string())

# ---- 2. MD-cell fate per group (mean absorption) ----
term_cols = [c for c in a.obs.columns if c.startswith("fate_")]
fate_tab = a.obs[term_cols].copy()
fate_tab["group"] = grp
fate_tab["sub"] = sub
md = fate_tab[fate_tab["sub"] == MD].copy()
print("\n=== MD 细胞数 / 组 ===")
print(md.groupby("group").size().to_string())

print("\n=== MD 命运分岔（平均吸收概率 %，按组）===")
# rename cols back to subtype (fate_M1-like_NOS2_IL1B_ -> M1-like ...)
col2sub = {c: c.replace("fate_","").replace("_"," ").replace("NOS2 IL1B","NOS2/IL1B")
           for c in term_cols}
# better: map by known replacements
rep = {"fate_": "", "_TAM": " TAM", "M1_like_NOS2_IL1B_":"M1-like (NOS2/IL1B)",
       "Inflammatory_chemokine":"Inflammatory chemokine",
       "SPP1_TAM":"SPP1+ TAM","C1q_TAM":"C1q+ TAM","Monocyte":"Monocyte",
       "Proliferating":"Proliferating","ISG_IFN":"ISG/IFN","Mac_unlabeled":"Mac_unlabeled"}
def clean(c):
    for k,v in rep.items():
        c = c.replace(k,v)
    return c
mdnum = md[term_cols]
mdnum = mdnum.rename(columns={c: clean(c) for c in term_cols})
per_group = md.groupby("group")[term_cols].mean() * 100
per_group = per_group.rename(columns={c: clean(c) for c in term_cols})
order = ["M1-like (NOS2/IL1B)","SPP1+ TAM","Inflammatory chemokine","C1q+ TAM","ISG/IFN",
         "Monocyte","Proliferating","Mac_unlabeled"]
order = [o for o in order if o in per_group.columns]
print(per_group[order].round(1).to_string())

# mature TAM commitment per group
mature = ["M1-like (NOS2/IL1B)","SPP1+ TAM","Inflammatory chemokine","C1q+ TAM","ISG/IFN"]
per_group["mature_TAM_sum"] = per_group[[c for c in mature if c in per_group.columns]].sum(axis=1)
print("\n=== 成熟 TAM 承诺（MD 命运合计 %，按组）===")
print(per_group[["mature_TAM_sum"]].round(1).to_string())

# save
per_group[order + ["mature_TAM_sum"]].round(4).to_csv(os.path.join(OUT,"group_md_fate_summary.csv"))
comp.round(3).to_csv(os.path.join(OUT,"group_pool_composition.csv"))
print("\nsaved group_md_fate_summary.csv + group_pool_composition.csv")
