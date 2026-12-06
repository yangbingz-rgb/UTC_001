"""GLIPH2 风格的 CDR3 motif 聚类（BLOSUM62 Smith-Waterman 局部比对）。

看扩增克隆之间是否有共享 motif（暗示识别相同抗原）。
"""
import anndata as ad
import numpy as np
import pandas as pd
import parasail

# 收集扩增克隆（CDR3 + V gene）
a = ad.read_h5ad("data/laco_exp1_tcr_annotated.h5ad")
o = a.obs
tcr = o[o.has_tcr].copy()
tcr["clone"] = tcr["TRB_CDR3"].astype(str)
tcr.loc[tcr["clone"] == "", "clone"] = tcr["TRA_CDR3"].astype(str)
tcr = tcr[tcr["clone"] != ""]
freq = tcr["clone"].value_counts()
expanded = freq[freq >= 2]
# 取扩增克隆的 V gene（多数）
vmap = tcr.groupby("clone")["TRBV"].agg(lambda s: s.value_counts().idxmax() if (s != "").any() else "")
cdr3s = list(expanded.index)
print(f"扩增克隆数: {len(cdr3s)}")


def sw_score(a, b):
    r = parasail.sw_trace(a, b, 11, 1, parasail.blosum62)
    return r.score, r.end_query - r.cigar.beg_query + 1 if hasattr(r, "cigar") else 0


# 两两局部比对，找高相似对（共享 motif）
# 归一化：score / min(len) 作为每残基平均打分（BLOSUM62 保守替换 ~4-6，相同 ~4-11）
print("\n=== 共享 motif 的克隆对（归一化 SW 分 >= 3.5 且比对长度 >= 4）===")
pairs = []
for i in range(len(cdr3s)):
    for j in range(i + 1, len(cdr3s)):
        a_, b_ = cdr3s[i], cdr3s[j]
        r = parasail.sw_trace(a_, b_, 11, 1, parasail.blosum62)
        score = r.score
        # 取比对片段长度
        import re
        cigar = r.cigar.decode() if isinstance(r.cigar, bytes) else str(r.cigar)
        alen = sum(int(n) for n, _ in re.findall(r"(\d+)([A-Z=])", cigar) if _ in "=X")
        if alen >= 4:
            norm = score / max(1, alen)
            if norm >= 3.5:
                pairs.append((a_, b_, score, alen, round(norm, 2)))

pairs.sort(key=lambda x: -x[4])
if pairs:
    for a_, b_, sc, al, nm in pairs[:40]:
        print(f"  {a_:20s} <-> {b_:20s}  score={sc} alen={al} norm={nm}")
else:
    print("  无显著共享 motif 对 → 扩增克隆彼此独立，多克隆（靶向不同表位）")

# 单连锁聚类（norm>=3.5 连边）
parent = {c: c for c in cdr3s}
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x
for a_, b_, sc, al, nm in pairs:
    ra, rb = find(a_), find(b_)
    if ra != rb:
        parent[rb] = ra
clusters = {}
for c in cdr3s:
    clusters.setdefault(find(c), []).append(c)
big = [c for c in clusters.values() if len(c) >= 2]
print(f"\n=== 聚类结果：{len(big)} 个 >=2 克隆的簇 ===")
for cl in big:
    print("  [" + ", ".join(f"{c}({expanded[c]})" for c in sorted(cl, key=lambda x:-expanded[x])) + "]")
