# -*- coding: utf-8 -*-
"""Cross-validate cl5 as genuinely articulated: distinguish TWO NK effector programs.
Program A = classic granzyme-B/perforin cytotoxic degranulation (Gzmb,Prf1,Gzmc,Klrk1,Ncr1,...)
Program B = type-1 effector / cytokine-chemokine (Gzma,Ccl5,Nkg7,Cxcl10,Il18r1,Ifngr1,Il2rb,Eomes,Tbx21).
Show cl5 is Program-B high (and Program-A not higher) -> 'armed' = type-1 effector, NOT granzyme-B killer.
Plus residency / homing / circulation markers. Records CD107a(Lamp1)/protein limitation.
"""
import os, sys
import numpy as np
import pandas as pd
import anndata as an
import scanpy as sc
from scipy import stats
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
import matplotlib as mpl
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sc.settings.n_jobs = 1
sc.settings.verbosity = 0
mpl.rcParams["figure.autolayout"] = False
plt.ioff()

DATA = r"C:\Users\ZYB\biomn\data"
BASE = os.path.join(DATA, "laco_exp1_velocity_base.h5ad")
OUT = os.path.join(DATA, "velocity", "nk_mechanism", "killer")
os.makedirs(OUT, exist_ok=True)

PROG_A = ["Gzmb", "Gzmc", "Prf1", "Klrk1", "Ncr1", "Klrc1", "Klrd1"]      # classic granzyme-B/perforin/NK-receptor killer
PROG_B = ["Gzma", "Ccl5", "Nkg7", "Cxcl10", "Fasl", "Tbx21", "Eomes", "Il18r1", "Ifngr1", "Il2rb"]  # type-1 effector / cytokine-chemokine
RES = ["Itgae", "Cd69", "S1pr5", "Sell", "Ccr7", "Cx3cr1", "Itgam", "Itgax", "Itgb1",
       "Il18r1", "Ifngr1", "Il2rb", "Gzma", "Nkg7"]
ALL_DE = ["Gzma", "Gzmb", "Gzmc", "Prf1", "Klrk1", "Ncr1", "Klrc1", "Klrd1", "Ccl5", "Cxcl10",
          "Fasl", "Cd48", "Tbx21", "Eomes", "Zeb2", "Lamp1", "Itgae", "Cd69", "S1pr5", "Sell",
          "Ccr7", "Cx3cr1", "Itgam", "Itgax", "Itgb1", "Il18r1", "Ifngr1", "Il2rb"]

def main():
    a = an.read_h5ad(BASE)
    nk = a[a.obs["singler_simple"] == "NK"].copy()
    p = nk.copy()
    sc.pp.highly_variable_genes(p, n_top_genes=500, flavor="seurat")
    p = p[:, p.var["highly_variable"]].copy()
    sc.pp.scale(p, max_value=10)
    sc.tl.pca(p, n_comps=15, random_state=0)
    sc.pp.neighbors(p, n_neighbors=20, n_pcs=12, random_state=0)
    sc.tl.umap(p, random_state=0)
    sc.tl.leiden(p, resolution=0.8, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    cl = p.obs["leiden"].astype(str).values
    grp = nk.obs["group"].values

    def gex(g):
        if g not in nk.var_names:
            return None
        i = list(nk.var_names).index(g)
        return np.asarray(nk.X[:, i].todense()).ravel()

    def pscore(genes, nk, cl):
        gs = [g for g in genes if gex(g) is not None]
        Z = np.zeros(nk.n_obs)
        for g in gs:
            x = gex(g)
            if x.std() > 0:
                Z += (x - x.mean()) / x.std()
        return Z / len(gs), gs

    pa, gA = pscore(PROG_A, nk, cl)
    pb, gB = pscore(PROG_B, nk, cl)
    print("PROG_A (granzyme-B/perforin killer) genes:", gA, " present")
    print("PROG_B (type-1 effector/cytokine) genes:", gB, " present")
    print("\nprogram score by subcluster (mean):")
    tab = pd.DataFrame({"cl": cl, "A": pa, "B": pb}).groupby("cl")[["A", "B"]].mean().round(2)
    print(tab.to_string())
    print("\ncl5 vs cl2:  A(classic killer) p=%.2e ; B(type-1 effector) p=%.2e" % (
        stats.mannwhitneyu(pa[cl == "5"], pa[cl == "2"], alternative="two-sided").pvalue,
        stats.mannwhitneyu(pb[cl == "5"], pb[cl == "2"], alternative="two-sided").pvalue))
    print("cl5 vs group N: A p=%.2e ; B p=%.2e" % (
        stats.mannwhitneyu(pa[cl == "5"], pa[grp == "N"], alternative="two-sided").pvalue,
        stats.mannwhitneyu(pb[cl == "5"], pb[grp == "N"], alternative="two-sided").pvalue))

    # marker table per subcluster
    rows = []
    for g in ALL_DE:
        x = gex(g)
        if x is None:
            continue
        rec = {"gene": g}
        for c in sorted(set(cl)):
            rec["cl%s" % c] = x[cl == c].mean()
        rows.append(rec)
    T = pd.DataFrame(rows).set_index("gene")
    T.to_csv(os.path.join(OUT, "nk_marker_by_subcluster.csv"))
    print("\nresidency/homing markers (cl5 vs cl2):")
    print(T.loc[[g for g in ["Itgae", "Cd69", "S1pr5", "Sell", "Ccr7", "Cx3cr1", "Itgam", "Itgax", "Itgb1", "Il18r1", "Ifngr1", "Il2rb"] if g in T.index]].round(2).to_string())

    lamp = gex("Lamp1")
    print("\nCD107a/LAMP1 mRNA is constitutively expressed (lysosomal), NOT a degranulation readout;",
          "surface CD107a translocation & Gzma protein are NOT measurable in 10x RNA. Lamp1 cl5=%.2f cl2=%.2f." %
          (lamp[cl == "5"].mean(), lamp[cl == "2"].mean()))

    nk.obs["progA"] = pa; nk.obs["progB"] = pb
    nk.obs[["group", "leiden", "progA", "progB"]].to_csv(
        os.path.join(OUT, "nk_program_obs.csv"))

    # ---- Figure 1: program A vs B scatter colored by cl5 vs cl2 ----
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    for c, col in [("5", "#d62728"), ("2", "#6baed6"), ("3", "#e31a1c"), ("4", "#6a51a3")]:
        axes[0].scatter(pa[cl == c], pb[cl == c], s=16, c=col, alpha=0.7, label="cl%s" % c)
    axes[0].set_xlabel("Program A (granzyme-B/perforin killer)"); axes[0].set_ylabel("Program B (type-1 effector/cytokine)")
    axes[0].set_title("cl5 vs cl2: two distinct NK effector programs\n(A p=%.2e, B p=%.2e)" % (
        stats.mannwhitneyu(pa[cl == "5"], pa[cl == "2"]).pvalue,
        stats.mannwhitneyu(pb[cl == "5"], pb[cl == "2"]).pvalue))
    axes[0].legend(frameon=False)
    # boxplot B by subcluster
    order = sorted(set(cl))
    bp = axes[1].boxplot([pb[cl == c] for c in order], tick_labels=order, patch_artist=True, widths=0.55, medianprops=dict(color="black"))
    for bx, c in zip(bp["boxes"], plt.cm.tab10(np.linspace(0, 1, len(order)))):
        bx.set_facecolor(c); bx.set_alpha(0.6)
    axes[1].set_title("Program B (type-1 effector) score by sub-cluster"); axes[1].set_xlabel("subcluster"); axes[1].set_ylabel("score")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "nk_program_A_vs_B.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 2: residency/homing profile cl5 vs cl2 ----
    resg = [g for g in RES if g in nk.var_names]
    fig, ax = plt.subplots(figsize=(9, 4.6))
    x = np.arange(len(resg))
    ax.bar(x - 0.2, [gex(g)[cl == "5"].mean() for g in resg], 0.4, label="cl5 (LC effector)", color="#d62728", alpha=0.85)
    ax.bar(x + 0.2, [gex(g)[cl == "2"].mean() for g in resg], 0.4, label="cl2 (granzyme store)", color="#6baed6", alpha=0.85)
    ax.set_xticks(x); ax.set_xticklabels(resg, rotation=40, ha="right", fontsize=8)
    ax.set_ylabel("mean log1p-CPM"); ax.set_title("Residency / homing / circulation markers: cl5 vs cl2")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "nk_residency_profile.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 3: heatmap markers x subcluster (z rows) ----
    mark = [g for g in ALL_DE if g in nk.var_names]
    mat = np.vstack([gex(g) for g in mark])
    SM = pd.DataFrame({c: mat[:, cl == c].mean(axis=1) for c in sorted(set(cl))}, index=mark)
    SMz = (SM.sub(SM.mean(axis=1), axis=0)).div(SM.std(axis=1), axis=0)
    fig, ax = plt.subplots(figsize=(7, 13))
    im = ax.imshow(SMz.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
    ax.set_xticks(range(len(SMz.columns))); ax.set_xticklabels(SMz.columns)
    ax.set_yticks(range(len(SMz.index))); ax.set_yticklabels(SMz.index, fontsize=8)
    ax.set_title("NK markers by sub-cluster (row z-score)\nProgram A+B + residency", fontsize=11)
    plt.colorbar(im, ax=ax, shrink=0.6)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "nk_killer_markers_heatmap.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

    print("\nSaved outputs to", OUT)

if __name__ == "__main__":
    main()
