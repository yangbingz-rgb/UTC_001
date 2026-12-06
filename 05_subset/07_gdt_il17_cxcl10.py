# -*- coding: utf-8 -*-
"""IL-17 vs CXCL10 axis quantification for clean gdT17 (cl0 removed)."""
import os, sys
import numpy as np
import pandas as pd
import anndata as an
import scanpy as sc
from scipy import stats
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sc.settings.n_jobs = 1; sc.settings.verbosity = 0
plt.ioff()

DATA = r"C:\Users\ZYB\biomn\data"
BASE = os.path.join(DATA, "laco_exp1_velocity_base.h5ad")
OUT = os.path.join(DATA, "velocity", "gdt_clean")

def main():
    b = an.read_h5ad(BASE)
    g = b[b.obs["singler_simple"] == "gdT"].copy()
    g.obs["group"] = g.obs["group"].astype(str)
    p = g.copy()
    sc.pp.highly_variable_genes(p, n_top_genes=400, flavor="seurat")
    p = p[:, p.var["highly_variable"]].copy()
    sc.pp.scale(p, max_value=10); sc.tl.pca(p, n_comps=15, random_state=0)
    sc.pp.neighbors(p, n_neighbors=15, n_pcs=12, random_state=0)
    sc.tl.leiden(p, resolution=0.6, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    cl = pd.Series(p.obs["leiden"].astype(str).values, index=p.obs_names)
    contam = set(cl[cl == "0"].index)
    # full-gene clean subset (query genes from the 23240-gene base, not the HVG subset)
    mask = [n not in contam for n in g.obs_names]
    gc = g[mask].copy()
    gc.obs["group"] = gc.obs["group"].astype(str)
    clmap = dict(zip(p.obs_names, p.obs["leiden"].astype(str)))
    gc.obs["subcl"] = [clmap[n] for n in gc.obs_names]
    grp = gc.obs["group"].values
    cl2 = gc.obs["subcl"].values

    def gx(gn, ad=gc):
        i = list(ad.var_names).index(gn); x = ad.X[:, i]
        if hasattr(x, "toarray"):
            x = x.toarray()
        return np.asarray(x).ravel()
    il = gx("Il17a"); cx = gx("Cxcl10"); ifn = gx("Ifng"); gzb = gx("Gzmb"); prf = gx("Prf1")

    # Figure: (A) Il17a vs Cxcl10 by group (bar); (B) % positive + double-positive
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    order = ["N", "C", "LC"]
    gcol = {"N": "#6baed6", "C": "#9e9ac8", "LC": "#d62728"}
    for gname in order:
        sel = grp == gname
        axes[0].plot([gname], [il[sel].mean()], "o", ms=10, color=gcol[gname], label="IL-17A" if gname == "N" else "")
        axes[0].plot([gname], [cx[sel].mean()], "s", ms=10, color=gcol[gname], mfc="none", label="CXCL10" if gname == "N" else "")
    axes[0].set_ylabel("mean log1p-CPM"); axes[0].set_xlabel("group (clean gdT17)")
    axes[0].set_title("IL-17A vs CXCL10 by arm\nLC: CXCL10 up (p=%.2e), IL-17A down vs N (p=%.2e)" % (
        stats.mannwhitneyu(cx[grp == "LC"], cx[grp == "N"]).pvalue,
        stats.mannwhitneyu(il[grp == "LC"], il[grp == "N"]).pvalue))
    axes[0].legend(frameon=False, fontsize=8)
    # B: positivity fractions
    widths = 0.25; x = np.arange(len(order))
    for k, (lab, mask) in enumerate([("IL-17A+", il > 0.5), ("CXCL10+", cx > 0.5), ("Both+", (il > 0.5) & (cx > 0.5))]):
        vals = [mask[grp == gg].mean() for gg in order]
        axes[1].bar(x + (k - 1) * widths, vals, widths, label=lab)
    axes[1].set_xticks(x); axes[1].set_xticklabels(order); axes[1].set_ylabel("fraction of cells")
    axes[1].set_title("IL-17A / CXCL10 positivity by arm"); axes[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "gdt_il17_cxcl10.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    print("IL-17/CXCL10 axis figure saved")
    # summary CSV
    rows = []
    for gname in order:
        sel = grp == gname
        rows.append({"group": gname, "n": int(sel.sum()), "Il17a": il[sel].mean(), "Cxcl10": cx[sel].mean(),
                     "Il17a_plus": float((il[sel] > 0.5).mean()), "Cxcl10_plus": float((cx[sel] > 0.5).mean()),
                     "Both_plus": float(((il[sel] > 0.5) & (cx[sel] > 0.5)).mean()),
                     "Ifng": ifn[sel].mean(), "Gzmb": gzb[sel].mean(), "Prf1": prf[sel].mean()})
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "gdt_il17_cxcl10_summary.csv"), index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False))

if __name__ == "__main__":
    main()
