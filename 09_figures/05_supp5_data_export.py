import os
import pandas as pd

XLSX = r"C:\Users\ZYB\Documents\BaiduSyncdisk\LACO-stim文章\For Submitting (2026-10-08)\bioRxiv submitting\Final versions\10.18 version\ED Figure 5 原始文件溯源及结果验证\Supplementary_Tables_scRNA_Fig5_EDFig5_v2_20261019.xlsx"
OUT = r"C:\Users\ZYB\Documents\BaiduSyncdisk\LACO-stim文章\For Submitting (2026-10-08)\bioRxiv submitting\Final versions\10.14 version\Figure 5 原始文件溯源及结果验证\EDFig5_rebuild\data"
os.makedirs(OUT, exist_ok=True)

want = ["S2_CD8T_states", "S6b_DC_modules", "S7b_CellChat_pathways",
        "S7c_CellChat_matched", "S7d_percell_genes", "S8_NK_gdT"]
for sh in want:
    d = pd.read_excel(XLSX, sheet_name=sh)
    p = os.path.join(OUT, sh + ".csv")
    d.to_csv(p, index=False, encoding="utf-8")
    print("%-24s %s -> %s rows x %s cols" % (sh, d.shape, len(d), len(d.columns)))

# also copy the two monocle3 / cellchat inputs we need
import shutil
copies = [
    (r"C:\Users\ZYB\biomn\data\laco_cd8_monocle3\MAY_DATASET\CLEAN_CD8_naiveroot_percell.csv", "CLEAN_CD8_naiveroot_percell.csv"),
    (r"C:\Users\ZYB\biomn\data\velocity\cellchat\cellchat_pathway_strength.csv", "cellchat_pathway_strength.csv"),
    (r"C:\Users\ZYB\biomn\data\velocity\cellchat\cellchat_matched_pathway_strength.csv", "cellchat_matched_pathway_strength.csv"),
    (r"C:\Users\ZYB\.openclaw\workspace\cross_presentation\fig5j_scores_allDC.csv", "fig5j_scores_allDC.csv"),
]
for src, name in copies:
    if os.path.exists(src):
        shutil.copy(src, os.path.join(OUT, name))
        print("copied", name)
    else:
        print("MISSING", src)
