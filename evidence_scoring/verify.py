"""Independent consistency checks using archived numerical data and final tables."""
from pathlib import Path
import pandas as pd, numpy as np, json
from scipy.stats import rankdata
def bh_manual(p):
    p=np.asarray(p,float); order=np.argsort(p); q=np.empty(len(p)); q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]); return q
P=Path(__file__).resolve().parent
I,O=P/'inputs',P/'outputs'
def read(p):return pd.read_csv(p)
m=read(O/'primary_evidence_matrix.csv').set_index('candidate_gene')
b=read(I/'revised46_all_common_genes.csv.gz')
f=b[['padj_G','FDR_G','padj_T','FDR_T']].lt(.05).all(axis=1)
effects=b[['log2FoldChange_shrunk_G','logFC_G','log2FoldChange_shrunk_T','logFC_T']]
s=f & (effects.gt(0).all(axis=1)|effects.lt(0).all(axis=1))
assert s.sum()==848 and (s==b.strict).all() and len(b)==16676
for g in m.index:
    row=m.loc[g]
    ex=(2*row.bulk_score+2*row.external_E_evidence)/3
    sev=0.5 if g=='CFH' else 0
    score=ex+row.localization_score+sev+(row.score_genetics_0_4+row.score_qtl_0_2)/3
    assert abs(score-row.primary_score_0_7)<1e-10
assert m.primary_rank.to_list()==list(rankdata(-m.primary_score_0_7,method='min'))
assert m.sort_values('primary_rank').index.tolist()==['ITGAX','CFH','LYN','TNFSF15','ETS1','CARD9']
assert m.pseudobulk_contribution.sum()==0 and m.severity_contribution.sum()==.5
assert m.loc['ETS1','severity_reversal_flag']
assert set(m[m.external_E_evidence.eq(1)].index)=={'LYN','ETS1'}
a=read(O/'GSE286911_56_test_statistical_audit.csv')
assert len(a)==56 and len(a[['gene_symbol','broad_cell_class']].drop_duplicates())==56
for raw,adj in [('edgeR_PValue','BH_all56_edgeR'),('DESeq2_PValue','BH_all56_DESeq2')]:
    q=bh_manual(a[raw].fillna(1))
    np.testing.assert_allclose(q[a[raw].notna()],a.loc[a[raw].notna(),adj],rtol=1e-10,atol=1e-12)
bot=a.edgeR_PValue.lt(.05)&a.DESeq2_PValue.lt(.05)&(a.edgeR_log2FC*a.DESeq2_log2FC>0)
assert (bot==a.actual_nominal_both_p_lt05_same_direction).all()
assert a.category_nominal_discrepancy.sum()==1
p=read(I/'GSE210098_DESeq2_results.csv.gz')
q=read(I/'GSE210098_edgeR_results.csv.gz')
assert p.padj.lt(.05).sum()==95 and q.FDR.lt(.05).sum()==0
c=read(O/'common_four_component_26_candidate_audit.csv')
assert len(c)==26 and c.common_four_complete.sum()==20 and c.iloc[2].candidate_gene=='IRF8'
h=read(O/'historical_weight_simulation_exact_reproduction.csv').set_index('candidate_gene').sort_index()
k=read(I/'weight_sensitivity_summary.csv').set_index('candidate_gene').sort_index()
np.testing.assert_allclose(h[k.columns],k,rtol=1e-10,atol=1e-10)
r=read(O/'monte_carlo_rank_sensitivity.csv')
assert r.groupby('analysis').size().eq(6).all()
np.testing.assert_allclose(r.groupby('analysis').top1_pct.sum(),100)
np.testing.assert_allclose(r.groupby('analysis').top2_pct_fractional.sum(),200)
np.testing.assert_allclose(r.groupby('analysis').mean_rank.sum(),21)
grid=read(O/'deterministic_rule_grid.csv')
assert grid.scenario.nunique()==72 and len(grid)==432
print('PASS: independently recalculated strict bulk intersection, all six primary scores/ranks, severity BH and true nominal comparison, progression full FDR tallies, 26 candidate coverage, historical simulation reproduction, Monte Carlo rank mass, and 72-scheme grid.')
