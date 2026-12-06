"""差异分析：LC 的 Tex vs N/C 的 Tex（CD8 T），看 LC 的终末耗竭是否更浅。

用 Wilcoxon 秩和检验 + 关键 marker 对照。
"""
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

sc.settings.verbosity = 0

mouse = ad.read_h5ad("data/laco_exp1_merged.h5ad")          # 鼠基因 log1p-CPM
ann = pd.read_csv("data/laco_exp1_tcr_annotation.csv")       # 有 singler_simple + group + has_tcr

assert len(ann) == mouse.n_obs
simple = ann["singler_simple"].astype(str).values
grp = ann["group"].astype(str).values

X = mouse.X.tocsr()
gi = {g: i for i, g in enumerate(mouse.var_names)}
def col(g):
    return np.asarray(X[:, gi[g]].toarray()).ravel() if g in gi else np.zeros(mouse.n_obs)

Tcf7 = col("Tcf7"); Pdcd1 = col("Pdcd1"); Havcr2 = col("Havcr2")
Entpd1 = col("Entpd1"); Cd101 = col("Cd101"); Lag3 = col("Lag3")

cd8 = simple == "CD8 T"
tex = cd8 & (Tcf7 <= 0.5) & ((Havcr2 > 0.5) | (Entpd1 > 0.5) | (Cd101 > 0.5))
lc_tex = tex & (grp == "LC")
nc_tex = tex & (grp != "LC")
print(f"LC Tex: {lc_tex.sum()},  N/C Tex: {nc_tex.sum()}")

# ---- 关键 marker 对照（终端 vs 效应 vs 干性）----
print("\n=== 关键 marker：LC Tex vs N/C Tex（均值 + 阳性率 + MW p 值）===")
KEY = {
    "终末耗竭": ["Cd101", "Entpd1", "Havcr2", "Lag3", "Tox", "Tox2", "Tigit", "Ctla4", "Pdcd1"],
    "效应/细胞毒": ["Gzmb", "Gzmk", "Ifng", "Prf1", "Nkg7", "Ccl5", "Cx3cr1", "Klrg1", "Fasl"],
    "干性/祖": ["Tcf7", "Bach2", "Slamf6", "Cxcr5", "Il7r"],
}
print(f"  {'marker':10s} {'LC均值':>8s} {'NC均值':>8s} {'LC+%':>6s} {'NC+%':>6s} {'p值':>10s}  方向")
for cat, gs in KEY.items():
    print(f"  [{cat}]")
    for g in gs:
        if g not in gi:
            continue
        v = col(g)
        lc = v[lc_tex]; nc = v[nc_tex]
        lc_pos = (lc > 0.5).mean()*100; nc_pos = (nc > 0.5).mean()*100
        u, p = mannwhitneyu(lc, nc, alternative="two-sided")
        d = "LC↑" if lc.mean() > nc.mean() + 0.05 else ("LC↓" if lc.mean() < nc.mean() - 0.05 else "≈")
        print(f"  {g:10s} {lc.mean():8.2f} {nc.mean():8.2f} {lc_pos:6.1f} {nc_pos:6.1f} {p:10.2e}  {d}")

# ---- 全基因组 DE（Wilcoxon）----
print("\n=== 全基因组 Wilcoxon DE（LC Tex vs N/C Tex，正=LC 高）===")
sub = mouse[tex].copy()
sub.obs["is_lc"] = np.where(grp[tex] == "LC", "LC", "NC")
sc.tl.rank_genes_groups(sub, "is_lc", groups=["LC"], reference="NC", method="wilcoxon",
                        n_genes=5000)
dedf = sc.get.rank_genes_groups_df(sub, group="LC")
dedf = dedf[dedf["pvals_adj"] < 0.05].copy()
print(f"  显著 DEG（padj<0.05）: {len(dedf)}")
print("\n  LC 上调 top 25:")
print(dedf.sort_values("logfoldchanges", ascending=False).head(25)[["names", "logfoldchanges", "pvals_adj"]].to_string(index=False))
print("\n  LC 下调 top 25:")
print(dedf.sort_values("logfoldchanges").head(25)[["names", "logfoldchanges", "pvals_adj"]].to_string(index=False))

# 终端/效应基因在 DEG 里的位置
print("\n=== 关键基因的 logFC（LC vs N/C）===")
for g in ["Cd101", "Entpd1", "Havcr2", "Lag3", "Tox", "Pdcd1", "Gzmb", "Gzmk", "Ifng", "Prf1", "Nkg7", "Ccl5", "Tcf7", "Bach2", "Cx3cr1", "Klrg1", "Fasl", "Mki67"]:
    r = dedf[dedf["names"] == g]
    if len(r):
        print(f"  {g:10s} logFC={r.iloc[0]['logfoldchanges']:+.2f}  padj={r.iloc[0]['pvals_adj']:.2e}")
    else:
        print(f"  {g:10s} 不显著")

sub.write_h5ad("data/laco_exp1_tex_DE.h5ad")
dedf.to_csv("data/laco_exp1_LCtex_vs_NCtex_DEG.csv", index=False)
print("\n已保存 data/laco_exp1_LCtex_vs_NCtex_DEG.csv")
