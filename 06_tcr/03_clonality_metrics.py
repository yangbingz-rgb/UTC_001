import scanpy as sc, pandas as pd, numpy as np, io, sys, warnings
from scipy.stats import entropy
warnings.filterwarnings('ignore')
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

a = sc.read_h5ad('data/laco_exp1_tcr_annotated.h5ad')
obs = a.obs

# ---- which cell types carry TCR ----
print("=== has_tcr x cell_type_final (T cell subset) ===")
tct = ['CD8 T cell','CD4 T cell','Treg','gdT cell','NK cell','NKT','T cells']
ct = obs['cell_type_final'].astype(str)
tcr = obs['has_tcr'].astype(bool)
tab = pd.crosstab(ct, tcr)
tab = tab.loc[tab.sum(axis=1)>0]
print(tab.to_string())

# ---- restrict to TCR-bearing cells ----
t = obs[tcr].copy()
print("\nTCR cells total:", len(t))

# clonotype: use TRB_CDR3 (and TRA) as identity; fallback tcr_clonotype
t['clone'] = t['tcr_clonotype'].astype(str)
t.loc[t['clone']=='nan'] = t.loc[t['clone']=='nan','TRB_CDR3'].astype(str)
t['clone'] = t['clone'].fillna('NA')

def clonality(df):
    n = len(df)
    clones = df['clone'].value_counts()
    n_clone = len(clones)
    # expanded = clone size >= 2
    expanded = clones[clones>=2]
    p = clones / clones.sum()
    shannon = entropy(p.values)
    shannon_norm = shannon / np.log(len(p)) if len(p)>1 else 0
    top1 = clones.max()/n if n>0 else 0
    top5 = clones.sort_values(ascending=False).head(5).sum()/n if n>0 else 0
    return pd.Series(dict(n_cells=n, n_clonotypes=n_clone,
                          n_expanded_clones=len(expanded),
                          n_expanded_cells=int(expanded.sum()),
                          pct_expanded_cells=100*expanded.sum()/n if n>0 else 0,
                          top1_freq=top1, top5_freq=top5,
                          shannon=shannon, shannon_norm=shannon_norm,
                          max_clone_size=int(clones.max())))

print("\n=== Clonality by group (all TCR cells) ===")
res = t.groupby('group').apply(clonality).reset_index()
print(res.to_string(index=False))
res.to_csv('data/laco_exp1_clonality_by_group.csv', index=False)

# ---- CD8 vs CD4 composition of TCR cells per group ----
print("\n=== TCR cells: cell_type_final x group ===")
print(pd.crosstab(t['group'], t['cell_type_final']).to_string())

# ---- clonality separately for CD8 vs CD4 (expanded clones) ----
print("\n=== Clonality by group x major T lineage (CD8 T cell / CD4 T cell / Treg) ===")
for lin in ['CD8 T cell','CD4 T cell','Treg']:
    sub = t[t['cell_type_final']==lin]
    if len(sub)==0: continue
    r = sub.groupby('group').apply(clonality).reset_index()
    print(f"\n--- {lin} ---")
    print(r.to_string(index=False))

# ---- top expanded clones: which cell type + group ----
print("\n=== Top 10 largest clones (across all groups) ===")
top = t['clone'].value_counts().head(10)
info = t.drop_duplicates('clone').set_index('clone')
for c in top.index:
    row = info.loc[c]
    print(f"  clone {c[:20]:20s} size={top[c]:4d}  group={row['group']}  cell_type={row['cell_type_final']}  TRB_CDR3={row['TRB_CDR3']}")
