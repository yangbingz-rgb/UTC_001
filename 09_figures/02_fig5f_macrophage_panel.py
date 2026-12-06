# -*- coding: utf-8 -*-
"""Regenerate Fig 5g (macrophage-subtype composition) from the mac_sub object
(raw counts, the convention used elsewhere in Results), replacing the drifted
'group_pool_composition.csv' source (which also carried an extra 'Monocyte' class).
Style matches tmp_ms_fig5_redraw.py. Backs up the previous panel."""
import os, sys, shutil
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.stdout.reconfigure(encoding="utf-8")

W   = r"C:\Users\ZYB\.openclaw\workspace"
OUT = os.path.join(W, "ms_fig5_pub")
GROUP_ORDER = ["N", "C", "LC"]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9,
    "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "axes.linewidth": 0.6, "savefig.dpi": 300,
    "savefig.bbox": "tight", "figure.facecolor": "white",
})

# ---- composition from mac_sub (raw), matching Results convention ----
mac = pd.read_csv(os.path.join(W, "laco_mc38", "laco_exp1_mac_sub.csv"), index_col=0)
mac.columns = [c.strip() for c in mac.columns]
mac["group"] = mac["group"].astype(str).str.strip().str.strip("'\"")
ct = pd.crosstab(mac["mac_subtype"], mac["group"])[GROUP_ORDER]
pct = 100 * ct / ct.sum()
print("=== mac_sub counts ==="); print(ct)
print("=== mac_sub % of macrophage compartment ==="); print(pct.round(1).to_string())
assert pct.sum().round(6).eq(100).all(), "columns must sum to 100 (no Monocyte class expected)"

# ---- panel ----
sub_ord = ["Monocyte-derived", "M1-like (NOS2/IL1B)", "SPP1+ TAM", "Inflammatory chemokine",
           "C1q+ TAM", "ISG/IFN", "Proliferating"]
sub_lab = {"Monocyte-derived": "Monocyte-derived", "M1-like (NOS2/IL1B)": "M1-like",
           "SPP1+ TAM": "SPP1$^+$ TAM", "Inflammatory chemokine": "Inflammatory chemokine",
           "C1q+ TAM": "C1q$^+$ TAM", "ISG/IFN": "ISG/IFN", "Proliferating": "Proliferating"}
sub_col = {"Monocyte-derived": "#16A085", "M1-like (NOS2/IL1B)": "#2980B9",
           "SPP1+ TAM": "#922B21", "Inflammatory chemokine": "#E67E22",
           "C1q+ TAM": "#8E44AD", "ISG/IFN": "#27AE60", "Proliferating": "#95A5A6"}

# back up old panel
old = os.path.join(OUT, "Fig5g_mac_subtypes.png")
if os.path.exists(old):
    shutil.copyfile(old, os.path.join(OUT, "Fig5g_mac_subtypes_group_pool_backup.png"))
    print("backed up old -> Fig5g_mac_subtypes_group_pool_backup.png")

fig, ax = plt.subplots(figsize=(4.6, 3.2))
bottom = np.zeros(len(GROUP_ORDER))
for s in sub_ord:
    vals = pct.loc[s, GROUP_ORDER].values
    ax.bar(GROUP_ORDER, vals, bottom=bottom, color=sub_col[s], width=0.55,
           edgecolor="white", linewidth=0.3, label=sub_lab[s])
    bottom += vals
ax.set_ylabel("% of macrophage compartment")
ax.set_xticks(range(len(GROUP_ORDER))); ax.set_xticklabels(GROUP_ORDER)
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=6)
fig.text(0.5, -0.015, "N: non-treatment  ·  C: CAR-T  ·  LC: LACO-CAR-T",
         ha="center", va="top", fontsize=6, color="#444444")
fig.savefig(os.path.join(OUT, "Fig5g_mac_subtypes.png"), dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("WROTE Fig5g_mac_subtypes.png")

# also drop a CSV for traceability
pct.round(2).to_csv(os.path.join(OUT, "Fig5g_source_mac_sub_pct.csv"))
print("WROTE Fig5g_source_mac_sub_pct.csv")
