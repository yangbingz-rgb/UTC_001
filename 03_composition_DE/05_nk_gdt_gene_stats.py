# -*- coding: utf-8 -*-
"""Rebuild S7d NK/gdT rows from the exact Fig.5g panel data (386 / 207 cells)."""
import io, sys, os
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu
import openpyxl

V2 = r"C:\Users\ZYB\Documents\BaiduSyncdisk\LACO-stim文章\For Submitting (2026-10-08)\bioRxiv submitting\Final versions\10.19\Figure5_pub_v2\data"
NK_CSV = os.path.join(V2, "nk_panelg_genes.csv")
GD_CSV = os.path.join(V2, "gdt_panelg_genes.csv")
OUT = r"C:\Users\ZYB\.openclaw\workspace\tmp"

NK_GENES = ["Ccl5", "Gzmb", "Prf1", "Tigit", "Klrc1", "Pdcd1", "Havcr2"]
GD_GENES = ["Il17a", "Cxcl10", "Pdcd1"]

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)

def build(csv, comp, genes):
    d = pd.read_csv(csv)
    print("%s: n=%d, groups=%s" % (comp, len(d), d.group.value_counts().to_dict()))
    rows = []
    for g in genes:
        v = d[g].values; grp = d.group.values
        rec = {"compartment": comp, "subset": comp, "gene": g}
        for gg in ["N", "C", "LC"]:
            vv = v[grp == gg]
            rec["n_" + gg] = int(len(vv)); rec["mean_" + gg] = float(vv.mean())
            rec["pct_" + gg] = float((vv > 0).mean() * 100)
        rec["delta_LC_minus_N"] = rec["mean_LC"] - rec["mean_N"]
        rec["delta_LC_minus_C"] = rec["mean_LC"] - rec["mean_C"]
        for a, b in [("LC", "N"), ("LC", "C")]:
            rec["p_%s_vs_%s" % (a, b)] = float(mannwhitneyu(v[grp == a], v[grp == b]).pvalue)
        rows.append(rec)
    df = pd.DataFrame(rows)
    df["q_LC_vs_N"] = bh(df["p_LC_vs_N"]); df["q_LC_vs_C"] = bh(df["p_LC_vs_C"])
    return df

new = pd.concat([build(NK_CSV, "NK", NK_GENES), build(GD_CSV, "gdT", GD_GENES)], ignore_index=True)
new.to_csv(os.path.join(OUT, "S7d_NK_gdT_rebuilt.csv"), index=False)
print("\nrebuilt NK/gdT:")
print(new[["compartment", "gene", "mean_N", "mean_C", "mean_LC", "delta_LC_minus_C", "q_LC_vs_C"]].round(4).to_string(index=False))

# ---- replace rows in the three supplements ----
FILES = [
    r"C:\Users\ZYB\Documents\BaiduSyncdisk\LACO-stim文章\For Submitting (2026-10-08)\bioRxiv submitting\Final versions\11.05\BioRxiv submit\Supplementary_Tables_S1-S10.xlsx",
    r"C:\Users\ZYB\Documents\BaiduSyncdisk\LACO-stim文章\For Submitting (2026-10-08)\bioRxiv submitting\Final versions\10.19\Supplementary_Tables_S1-S10.xlsx",
    r"C:\Users\ZYB\Documents\BaiduSyncdisk\LACO-stim文章\For Submitting (2026-10-08)\bioRxiv submitting\Final versions\10.28\Supplementary_Tables_S1-S10.xlsx",
]
for f in FILES:
    wb = openpyxl.load_workbook(f)
    ws = wb["S7d_percell_gene_stats"]
    hdr = [c.value for c in ws[1]]
    ci = hdr.index("compartment")
    # delete existing NK / gdT rows (bottom-up)
    for r in range(ws.max_row, 1, -1):
        if ws.cell(row=r, column=ci + 1).value in ("NK", "gdT"):
            ws.delete_rows(r)
    for _, row in new.iterrows():
        ws.append([row[h] if h in new.columns else None for h in hdr])
    wb.save(f)
    print("updated:", os.path.basename(os.path.dirname(f)), "| rows now:", ws.max_row - 1)
