"""从 consensus 数据提取完整 TCR（V(D)J + 恒定区全长 nt），覆盖优势/次优势克隆 + 配对 α。

注意：同一 TRB CDR3 可能配对不同 TRA（=不同 clonotype），主配对是频率最高的那个。
"""
import re
import pandas as pd

BASE = r"C:\RNA seq projects\LACO_exp1\LC\vdj_t"

fasta = {}
cur = None
for line in open(BASE + r"\consensus.fasta"):
    if line.startswith(">"):
        cur = line[1:].strip().split()[0]
        fasta[cur] = []
    else:
        fasta[cur].append(line.strip())
fasta = {k: "".join(v) for k, v in fasta.items()}

ann = pd.read_csv(BASE + r"\consensus_annotations.csv", dtype=str)


def fid(cid):
    """consensus_id (clonotype1_consensus1) -> fasta 头部 (clonotype1_consensus_1)"""
    return re.sub(r"consensus(\d)", r"consensus_\1", cid)


def get_full(cdr3):
    trbs = ann[(ann["chain"] == "TRB") & (ann["cdr3"] == cdr3)]
    if len(trbs) == 0:
        return None
    # 主 clonotype = 第一条（按 clonotype 编号最小 = 频率最高）
    main = trbs.iloc[0]
    clono = main["clonotype_id"]
    trb_full = fasta.get(fid(main["consensus_id"]), "")
    tra = ann[(ann["clonotype_id"] == clono) & (ann["chain"] == "TRA")]
    res = {
        "cdr3": cdr3,
        "n_clonotypes": len(trbs),
        "clonotype": clono,
        "TRB_v": main["v_gene"], "TRB_j": main["j_gene"], "TRB_c": main["c_gene"],
        "TRB_cdr3_nt": main["cdr3_nt"],
        "TRB_full_nt": trb_full,
        "TRA_full_nt": "", "TRA_v": "", "TRA_j": "", "TRA_c": "", "TRA_cdr3": "", "TRA_cdr3_nt": "",
    }
    if len(tra):
        t = tra.iloc[0]
        res.update({
            "TRA_v": t["v_gene"], "TRA_j": t["j_gene"], "TRA_c": t["c_gene"],
            "TRA_cdr3": t["cdr3"], "TRA_cdr3_nt": t["cdr3_nt"],
            "TRA_full_nt": fasta.get(fid(t["consensus_id"]), ""),
        })
    # 其它 TRA 配对（同 TRB CDR3 但不同 clonotype）
    alt = []
    for _, r in trbs.iloc[1:].iterrows():
        t2 = ann[(ann["clonotype_id"] == r["clonotype_id"]) & (ann["chain"] == "TRA")]
        alt_tra = t2.iloc[0]["cdr3"] if len(t2) else "(无 TRA)"
        alt.append(f"{r['clonotype_id']}+{alt_tra}")
    res["alt_pairings"] = alt
    return res


targets = ["CASSRTKNTLYF", "CASSLDRNLYEQYF", "CAWSPPRGRGQDTQYF", "CASSPTGTVNTEVFF",
           "CASSDEDWGGSAETLYF", "CASSLDRAERLFF", "CASSGGSWDTQYF", "CASSPGQGAREQYF",
           "CASSRTGGLEQYF", "CASSDSNTEVFF"]

out = ["# 完整 TCR（V(D)J + 恒定区全长 nt）—— LC 组优势/次优势克隆",
       "# 来源: consensus.fasta + consensus_annotations.csv (10x Cell Ranger VDJ)"]
for t in targets:
    r = get_full(t)
    if not r:
        continue
    print(f"\n### {t}  (主 clonotype={r['clonotype']}, 共 {r['n_clonotypes']} 个 clonotype)")
    print(f"  TRB: {r['TRB_v']} | {r['TRB_j']} | {r['TRB_c']}  全长 {len(r['TRB_full_nt'])}nt")
    if r["TRA_full_nt"]:
        print(f"  TRA: {r['TRA_v']} | {r['TRA_j']} | {r['TRA_c']}  CDR3={r['TRA_cdr3']}  全长 {len(r['TRA_full_nt'])}nt")
    else:
        print(f"  TRA: (主 clonotype 无 TRA 共识)")
    if r["alt_pairings"]:
        print(f"  其它 TRA 配对: {r['alt_pairings']}")
    out.append(f"\n>TRB_{t}_{r['TRB_v']}_{r['TRB_c']}_full-nt")
    out.append(r["TRB_full_nt"])
    if r["TRA_full_nt"]:
        out.append(f">TRA_{r['TRA_cdr3']}_{r['TRA_v']}_{r['TRA_c']}_full-nt")
        out.append(r["TRA_full_nt"])

with open("data/laco_exp1_clones_full_TCR.fa", "w") as f:
    f.write("\n".join(out))
print("\n已保存 data/laco_exp1_clones_full_TCR.fa")
