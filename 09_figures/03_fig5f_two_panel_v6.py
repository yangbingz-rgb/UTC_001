# -*- coding: utf-8 -*-
"""Fig.5f 2-panel v3: robust layout — two independent columns, unified row labels,
heatmap colourbar attached inside the heatmap column, right panel invert_yaxis."""
import io, sys, os
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.axes_grid1 import make_axes_locatable

W = r"C:\Users\ZYB\.openclaw\workspace"
OUT = os.path.join(W, "ms_fig5_pub")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "axes.titlesize": 9.5,
    "axes.labelsize": 8,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7,
    "axes.linewidth": 0.6,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "figure.facecolor": "white",
})

SUBS = ["SPP1+ TAM", "C1q+ TAM", "Inflammatory chemokine", "M1-like (NOS2/IL1B)",
        "Monocyte-derived", "ISG/IFN", "Proliferating"]
SHORT = {"SPP1+ TAM": "SPP1+ TAM", "C1q+ TAM": "C1q+ TAM",
         "Inflammatory chemokine": "Inflam. chemokine", "M1-like (NOS2/IL1B)": "M1-like",
         "Monocyte-derived": "Monocyte-derived", "ISG/IFN": "ISG/IFN",
         "Proliferating": "Proliferating"}

mt = pd.read_csv(os.path.join(W, "figs_spp1tam", "main_module_subtype_table.csv"))
cons = pd.read_csv(os.path.join(W, "figs_spp1tam", "main_module_consistency.csv"))
pool = pd.read_csv(os.path.join(W, "figs_spp1tam", "main_pooled_module_scores.csv"))
pool.columns = [c.strip() for c in pool.columns]
pool = pool.rename(columns={"Unnamed: 0": "module"})

modules = [m for m in pool["module"].tolist()]
cons = cons.set_index("module")

D = np.full((len(modules), len(SUBS)), np.nan)
Q = np.full((len(modules), len(SUBS)), np.nan)
NLAB = []
for j, st in enumerate(SUBS):
    sub = mt[mt["subtype"] == st].set_index("module")
    nLC = int(sub.loc[modules[0], "nLC"])
    nC = int(sub.loc[modules[0], "nC"])
    NLAB.append(f"{SHORT[st]}\n(n={nLC}/{nC})")
    for i, m in enumerate(modules):
        D[i, j] = sub.loc[m, "d_LC_C"]
        Q[i, j] = sub.loc[m, "q_LC_C"]
RELIABLE = [st for st in SUBS if int(mt[mt.subtype == st].iloc[0]["nLC"]) >= 250]

def stars(q):
    if np.isnan(q): return ""
    if q < 0.001: return "***"
    if q < 0.01: return "**"
    if q < 0.05: return "*"
    return ""

def pooled(mod, grp):
    v = [mt[(mt.module == mod) & (mt.subtype == st)][grp].mean() for st in RELIABLE]
    v = [x for x in v if not np.isnan(x)]
    return float(np.mean(v)) if v else np.nan

Z = np.zeros((len(modules), 3)); VAL = np.zeros((len(modules), 3))
for i, m in enumerate(modules):
    row = np.array([pooled(m, g) for g in ["C", "LC", "N"]])
    VAL[i] = row
    sd = row.std()
    Z[i] = (row - row.mean()) / (sd if sd > 0 else 1)

def wrap(m):
    m = m.replace("Scavenger / phagocytic", "Scavenger /\nphagocytic")
    m = m.replace("Lipid sensing (residency)", "Lipid sensing\n(residency)")
    m = m.replace("Recruited / monocytic", "Recruited /\nmonocytic")
    m = m.replace("Hypoxia / glycolysis", "Hypoxia /\nglycolysis")
    m = m.replace("Matrix remodelling", "Matrix\nremodelling")
    return m

# unified row labels for BOTH panels (wrap + direction arrow)
ROW_LAB = [wrap(m) + ("  \u2193" if cons.loc[m, "mean_delta"] < 0 else "  \u2191") for m in modules]

fig, (axL, axR) = plt.subplots(1, 2, figsize=(12.0, 8.2),
                               gridspec_kw={"width_ratios": [2.0, 1.35], "wspace": 0.55})

# ---------------- left: heat map (LC vs C) ----------------
vlim = 1.6
im = axL.imshow(D, cmap="RdBu_r", vmin=-vlim, vmax=vlim, aspect="auto")
axL.set_xticks(range(len(SUBS)))
axL.set_xticklabels(NLAB, fontsize=7.5, rotation=32, ha="right", rotation_mode="anchor")
for lab, st in zip(axL.get_xticklabels(), SUBS):
    if st not in RELIABLE:
        lab.set_color("#888888")
axL.set_yticks(range(len(modules)))
axL.set_yticklabels(ROW_LAB, fontsize=7.6)
for i, m in enumerate(modules):
    for j, st in enumerate(SUBS):
        v = D[i, j]
        if np.isnan(v): continue
        axL.text(j, i, f"{v:.1f}{stars(Q[i, j])}", ha="center", va="center",
                 fontsize=7.0, color="w" if abs(v) > vlim * 0.62 else "k")
for j, st in enumerate(SUBS):
    if st not in RELIABLE:
        axL.add_patch(Rectangle((j - 0.5, -0.5), 1, len(modules), fill=True,
                                facecolor="white", alpha=0.55, lw=0, zorder=3))
axL.set_title("LACO-CAR-T \u2212 CAR-T alone\nper-subtype module shift (log1p-CPM)", fontsize=9.5, pad=8)
axL.tick_params(length=0)
# colourbar attached inside the left column (right edge of heatmap)
divL = make_axes_locatable(axL)
caxL = divL.append_axes("right", size="4%", pad=0.15)
cbL = fig.colorbar(im, cax=caxL)
cbL.set_label("module score shift (log1p-CPM)", fontsize=7.5)
cbL.ax.tick_params(labelsize=6.5)
cbL.locator = MaxNLocator(nbins=5); cbL.update_ticks()

# ---------------- right: absolute module scores dot plot ----------------
xs, ys, cs, ss = [], [], [], []
for i in range(len(modules)):
    for j in range(3):
        xs.append(j)
        ys.append(len(modules) - 1 - i)
        cs.append(Z[i, j])
        ss.append(60 + 700 * max(0, (VAL[i, j] - np.nanmin(VAL)) / (np.nanmax(VAL) - np.nanmin(VAL) + 1e-9)))
sc = axR.scatter(xs, ys, c=cs, cmap="RdBu_r", vmin=-1.6, vmax=1.6, s=ss, edgecolor="k", lw=0.6)
axR.set_xticks([0, 1, 2])
axR.set_xticklabels(["CAR-T\nalone", "LACO-Stim\nCAR-T", "Non-\ntreatment"], fontsize=8)
axR.set_yticks(range(len(modules)))
axR.set_yticklabels(list(reversed(ROW_LAB)), fontsize=7.6)
axR.set_xlim(-0.6, 2.6)
axR.set_ylim(-0.5, len(modules) - 0.5)   # module 0 at top, matching heatmap order
axR.set_title("Absolute module scores across groups\n(mean of subtype means; size = score, colour = row z)", fontsize=9.5, pad=8)
axR.tick_params(length=0)
divR = make_axes_locatable(axR)
caxR = divR.append_axes("right", size="4%", pad=0.15)
cbR = fig.colorbar(sc, cax=caxR)
cbR.set_label("row z-score", fontsize=7.5)
cbR.ax.tick_params(labelsize=6.5)
cbR.locator = MaxNLocator(nbins=5); cbR.update_ticks()

# ---- size legend (module score) on the right panel ----
from matplotlib.lines import Line2D
vmin_, vmax_ = np.nanmin(VAL), np.nanmax(VAL)
def s_of(v):
    return 60 + 700 * max(0, (v - vmin_) / (vmax_ - vmin_ + 1e-9))
levs = [vmin_, (vmin_ + vmax_) / 2, vmax_]
handles = [Line2D([0], [0], marker="o", linestyle="none", markerfacecolor="#AAAAAA",
                  markeredgecolor="k", markeredgewidth=0.6, markersize=np.sqrt(s_of(v)) / 2)
           for v in levs]
leg = axR.legend(handles, [f"{v:.1f}" for v in levs], loc="lower right", frameon=False,
                 fontsize=6.6, title="module score", title_fontsize=7,
                 borderaxespad=0.3, handletextpad=0.6, labelspacing=1.1)

fig.text(0.5, 0.012,
         "Asterisks in the left heat map denote Benjamini-Hochberg-adjusted P values (two-sided Mann-Whitney U test). "
         "C1q\u207a TAM (n = 19 in LACO-CAR-T) was excluded from statistics and is greyed out. "
         "The CAR-T-versus-non-treatment contrast, per-module directional-consistency bars and the "
         "opposite-direction analysis (44 of 84 module-score pairs) are provided in Supplementary Table 5.",
         ha="center", va="bottom", fontsize=6.6, color="#333333")

out_png = os.path.join(OUT, "Fig5f_macrophage_reprogramming_2panel_noletters.png")
fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.25, facecolor="white")
plt.close(fig)
print("WROTE", out_png, os.path.getsize(out_png))
