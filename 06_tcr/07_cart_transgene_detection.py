import scanpy as sc, pandas as pd, numpy as np, io, sys, warnings
from scipy.stats import mannwhitneyu, entropy
warnings.filterwarnings('ignore')
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

a = sc.read_h5ad('data/laco_exp1_tcr_annotated.h5ad')
obs = a.obs.copy()

# a/b T cells with TCR
abT_mask = obs['cell_type_final'].isin(['CD8 T cell','CD4 T cell','Treg']) & obs['has_tcr'].astype(bool)
t = obs[abT_mask].copy()
t['cdr3'] = t['TRB_CDR3'].fillna('').astype(str)
t['cdr3'] = t['cdr3'].replace('','NA')

# clone identity = TRB_CDR3 (cross-group comparable). size = #cells
clone_size = t.groupby('cdr3')['cdr3'].transform('size')
t['clone_size'] = clone_size

# which groups does each clone appear in
clone_groups = t.groupby('cdr3')['group'].apply(lambda s: set(s)).to_dict()
t['clone_in_N'] = t['cdr3'].map(lambda c: 'N' in clone_groups[c])
t['clone_in_C'] = t['cdr3'].map(lambda c: 'C' in clone_groups[c])
t['clone_in_LC'] = t['cdr3'].map(lambda c: 'LC' in clone_groups[c])

# classification:
#  putative CAR-T clone = size>=2 AND present only in treated groups (C and/or LC), never N
t['is_CART_candidate'] = (t['clone_size'] >= 2) & (~t['clone_in_N']) & (t['clone_in_C'] | t['clone_in_LC'])
#  endogenous = everything else (N-present clones + all singletons + N-only)
t['is_endogenous'] = ~t['is_CART_candidate']

print("=== a/b T cells with TCR:", len(t), "===")
print("\nPutative CAR-T (treated-only expanded clones) cells:", t['is_CART_candidate'].sum())
print("Endogenous (rest) cells:", t['is_endogenous'].sum())

# clonality of endogenous (the key question: polyclonal vs oligoclonal)
def clon(df):
    n=len(df); sz=df['cdr3'].value_counts()
    p=sz/sz.sum(); h=entropy(p.values) if len(p)>1 else 0
    return pd.Series(dict(n_cells=n, n_clones=len(sz), top1=sz.max()/n if n else 0,
                          top5=sz.sort_values(ascending=False).head(5).sum()/n if n else 0,
                          pct_expanded=100*(sz>=2).sum()*sz[sz>=2].sum()/n if n else 0,
                          shannon_norm=(h/np.log(len(sz))) if len(sz)>1 else 0))

print("\n=== Clonality of ENDOGENOUS (non-CAR-T) a/b T cells, by group ===")
endo = t[t['is_endogenous']]
print(endo.groupby('group').apply(clon).round(4).to_string())

print("\n=== Clonality of PUTATIVE CAR-T cells, by group ===")
cart = t[t['is_CART_candidate']]
if len(cart): print(cart.groupby('group').apply(clon).round(4).to_string())
else: print("none")

# CD8/CD4 composition
print("\n=== CD8/CD4/Treg composition of putative CAR-T vs endogenous ===")
print("Putative CAR-T:")
print(cart['cell_type_final'].value_counts().to_string())
print("\nEndogenous:")
print(endo['cell_type_final'].value_counts().to_string())

# expression comparison (raw counts -> use pct expressing and mean)
genes = ['IL2RB','IL15RA','IL2RA','IL7R','IL12RB2','IL12RB1','IL18R1','IL18RAP','TBX21','STAT4','IFNG','CD28','NKG7','GZMB','PRF1']
gidx = {g: list(a.var_names).index(g) for g in genes if g in a.var_names}
X = a.X
if hasattr(X,'toarray'): X = X.toarray()
gex = pd.DataFrame(X, index=a.obs.index, columns=a.var_names)[[g for g in genes if g in gidx]]

print("\n=== Receptor/effector gene expression: putative CAR-T vs endogenous (% cells >0) ===")
for lab, sub in [('CAR-T(cand)', cart), ('Endogenous', endo)]:
    e = gex.loc[sub.index]
    pct = (e>0).mean()*100
    print(f"\n{lab} (n={len(sub)}):")
    print(pct.round(1).to_string())

print("\n=== Mann-Whitney: CAR-T(cand) vs Endogenous (LC+C groups pooled, CD8 only) ===")
cart_cd8 = cart[cart['cell_type_final']=='CD8 T cell']
endo_cd8 = endo[endo['cell_type_final']=='CD8 T cell']
for g in ['IL2RB','IL15RA','IL2RA','IL7R','IL12RB2','TBX21','IFNG','CD28','NKG7','GZMB']:
    if g not in gex.columns: continue
    x = gex.loc[cart_cd8.index, g].values; y = gex.loc[endo_cd8.index, g].values
    if len(x)>=5 and len(y)>=5:
        p = mannwhitneyu(x, y, alternative='two-sided').pvalue
        print(f"  {g:8s} CAR-T(mean {x.mean():.2f}) vs Endo(mean {y.mean():.2f})  p={p:.2e}")

# save
t.to_csv('data/laco_exp1_CART_inference.csv')
print("\nsaved data/laco_exp1_CART_inference.csv")
