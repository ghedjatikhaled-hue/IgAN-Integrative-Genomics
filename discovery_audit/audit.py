"""Discovery and source audit: independent re-tabulation of archived formal results (not a count-level refit)."""
from pathlib import Path
import json, hashlib
import pandas as pd
import numpy as np

P=Path(__file__).resolve().parent
I=P/'inputs'; O=P/'outputs'; O.mkdir(exist_ok=True)
cols=['gene_id','log2FoldChange_shrunk','padj','logFC','FDR']
def bulk(n):
    d=pd.read_csv(I/f'{n}_merged.csv.gz',usecols=cols)
    assert d.gene_id.is_unique
    return d.set_index('gene_id')
g,t43,t46=map(bulk,['glomerular','tubular43','tubular46'])
registered=pd.read_csv(I/'cross_compartment_confirmatory_consensus.csv.gz').set_index('gene_id')
prior=pd.read_csv(I/'previous_699_formal_confirmation.csv.gz').set_index('ensembl_gene_id')
assert registered.index.is_unique and prior.index.is_unique
def compare(t):
    d=g.join(t,how='inner',lsuffix='_G',rsuffix='_T')
    dg,dt=np.sign(d.log2FoldChange_shrunk_G),np.sign(d.log2FoldChange_shrunk_T)
    eg,et=np.sign(d.logFC_G),np.sign(d.logFC_T)
    d['DESeq2_cross']=(d.padj_G<.05)&(d.padj_T<.05)&(dg==dt)&(dg!=0)
    d['edgeR_cross']=(d.FDR_G<.05)&(d.FDR_T<.05)&(eg==et)&(eg!=0)
    d['all_four_same_direction']=(dg==dt)&(dg==eg)&(dg==et)&(dg!=0)
    d['strict']=d.DESeq2_cross&d.edgeR_cross&d.all_four_same_direction
    d['direction']=np.where(d.strict,np.where(dg>0,'up','down'),'not_strict')
    d['gene_symbol']=registered.gene_symbol.reindex(d.index)
    return d
a,b=compare(t43),compare(t46)
A=set(a.index[a.strict]); B=set(b.index[b.strict])
assert A==set(registered.index[registered.strict_both_methods_cross_fdr05]),'historical discrepancy'
assert len(A)==711 and len(prior)==699
def summary(d):
    return dict(common_genes=len(d),DESeq2_cross=int(d.DESeq2_cross.sum()),edgeR_cross=int(d.edgeR_cross.sum()),strict=int(d.strict.sum()),up=int((d.direction=='up').sum()),down=int((d.direction=='down').sum()),prior699_strict=len(set(d.index[d.strict])&set(prior.index)))
s={'historical43':summary(a),'revised46':summary(b),'strict_overlap':len(A&B),'strict_only43':len(A-B),'strict_only46':len(B-A),'strict_union':len(A|B),'jaccard':len(A&B)/len(A|B),'strict_retention_fraction':len(A&B)/len(A),'strict_overlap_direction_disagreements':int((a.loc[sorted(A&B),'direction']!=b.loc[sorted(A&B),'direction']).sum())}
for d,n in [(a,'historical43'),(b,'revised46')]:
    d.to_csv(O/f'{n}_all_common_genes.csv.gz',compression={'method':'gzip','mtime':0})
    d[d.strict].to_csv(O/f'{n}_strict_genes.csv')
m43=pd.read_csv(I/'metadata43.csv'); m46=pd.read_csv(I/'metadata46.csv'); mg=pd.read_csv(I/'metadata_glomerular.csv')
assert all(x.sample_id.is_unique for x in [m43,m46,mg])
assert set(m43.sample_id)<=set(m46.sample_id)
m=m46.assign(in_historical43=m46.sample_id.isin(m43.sample_id),in_revised46=True)
m['exclusion_identity_verified']=np.where(m.in_historical43,'not_applicable','no_inferred_from_order')
m.to_csv(O/'GSE175759_sample_registry.csv',index=False)
s['samples']={'historical43':m43.group.value_counts().to_dict(),'revised46':m46.group.value_counts().to_dict(),'glomerular':mg.group.value_counts().to_dict(),'historical_exclusions':m.loc[~m.in_historical43,'sample_id'].tolist(),'identical_GSM_between_compartments':len(set(m46.sample_id)&set(mg.sample_id))}
assert len(m.loc[~m.in_historical43])==3
c=pd.read_csv(I/'historical_26_candidate_registry.csv')
seven=(I/'KEY_TARGETS_gene_symbols.txt').read_text().split()
six=pd.read_csv(I/'frozen_six_candidate_registry.csv').candidate_gene.tolist()
assert len(c)==26 and len(seven)==7 and len(six)==6 and set(six)<set(seven)
c=c[['rank','candidate_gene','gene_id','locus','lead_variant','integrated_score','priority_tier','formal_bulk_support']].copy()
c['stage11A_seven']=c.candidate_gene.isin(seven)
c['stage11C_six']=c.candidate_gene.isin(six)
# The A1 target list may include a contextual gene outside Stage 6; retain all seven explicitly.
if set(seven)-set(c.candidate_gene):
    c=pd.concat([c,pd.DataFrame({'candidate_gene':sorted(set(seven)-set(c.candidate_gene)),'stage11A_seven':True,'stage11C_six':False})],ignore_index=True)
for symbol in set(seven)-set(pd.read_csv(I/'historical_26_candidate_registry.csv').candidate_gene):
    ids=registered.index[registered.gene_symbol==symbol].tolist()
    if len(ids)==1:
        c.loc[c.candidate_gene==symbol,'gene_id']=ids[0]
c['selection_note']=np.where(c.stage11C_six,'Stage11C six locus-linked targets; see frozen registry',np.where(c.stage11A_seven,'Stage11A contextual candidate; not ranked in Stage11C','Not in Stage11A frozen seven; individual selection rationale not established by available records'))
for d,n in [(a,'historical43'),(b,'revised46')]:
    x=d.reset_index()[['gene_id','strict','direction','log2FoldChange_shrunk_G','padj_G','logFC_G','FDR_G','log2FoldChange_shrunk_T','padj_T','logFC_T','FDR_T']]
    c=c.merge(x.rename(columns={col:col+'_'+n for col in x.columns if col!='gene_id'}),on='gene_id',how='left',validate='many_to_one')
c.to_csv(O/'target_selection_and_bulk_audit.csv',index=False)
# Neither legacy metadata nor PC1/PC2 distances establish the publisher's identities.
pca=pd.read_csv(I/'tubular46_PCA_coordinates.csv')
assert set(pca.sample_id)==set(m46.sample_id)
assert pca.condition.value_counts().to_dict()==m46.group.value_counts().to_dict()
pc=pca[pca.condition=='IgAN'].copy()
center=pc[['PC1','PC2']].median()
pc['distance_from_IgAN_PC1_PC2_median']=np.sqrt(((pc[['PC1','PC2']]-center)**2).sum(axis=1))
pc['distance_rank_largest_first']=pc.distance_from_IgAN_PC1_PC2_median.rank(ascending=False,method='min').astype(int)
pc['historically_excluded']=~pc.sample_id.isin(m43.sample_id)
pc.sort_values('distance_rank_largest_first').to_csv(O/'PCA_descriptive_outlier_audit.csv',index=False)
s['historical_exclusion_PCA_distance_ranks']=dict(zip(pc.loc[pc.historically_excluded,'sample_id'],pc.loc[pc.historically_excluded,'distance_rank_largest_first']))
s['strict46_unmapped_symbols_in_archive']=int(b.loc[b.strict,'gene_symbol'].isna().sum())
s['strict46_duplicate_nonmissing_symbols']=int(b.loc[b.strict,'gene_symbol'].dropna().duplicated().sum())
ann=pd.read_csv(I/'gene_annotation_mapping_used.csv').set_index('ensembl_gene_id')
assert ann.index.is_unique
s['strict46_unmapped_symbols_in_archive_annotation']=int(ann.gene_symbol.reindex(sorted(B)).isna().sum())
# Validation freeze uses stable Ensembl IDs rather than dropping ambiguous or unannotated IDs.
b.loc[b.strict,['gene_symbol','direction','log2FoldChange_shrunk_G','log2FoldChange_shrunk_T']].to_csv(O/'frozen_848_signed_Ensembl.csv')
s['six_strict43']=sorted(c.loc[c.stage11C_six&(c.strict_historical43==True),'candidate_gene'].tolist())
s['six_strict46']=sorted(c.loc[c.stage11C_six&(c.strict_revised46==True),'candidate_gene'].tolist())
s['stage6_candidates']=26; s['stage11A_seven']=seven; s['stage11C_six']=six
s['stage11A_candidates_outside_stage6']=sorted(set(seven)-set(pd.read_csv(I/'historical_26_candidate_registry.csv').candidate_gene))
s['historical699_strict_reproduced']=int(prior.strict_both_methods_both_compartments.sum())
q=pd.read_csv(I/'hematuria_proxy_coloc_default_summary.csv'); qp=pd.read_csv(I/'hematuria_proxy_coloc_prior_sensitivity.csv')
assert len(q)==116 and len(qp)==348
s['proxy_coloc']={'default_n':len(q),'prior_scenarios':len(qp),'max_default_PP_H4':float(q.PP_H4.max()),'dominant_hypotheses':q[['PP_H0','PP_H1','PP_H2','PP_H3','PP_H4']].idxmax(axis=1).value_counts().to_dict(),'default_class':q.final_class.value_counts().to_dict(),'all_scenario_max_PP_H4':float(qp.PP_H4.max())}
q.assign(phenotype='UKB+FinnGen hematuria-related proxy; not biopsy-proven IgAN',role='exploratory supplement only').to_csv(O/'proxy_coloc_audit.csv',index=False)
(O/'audit_summary.json').write_text(json.dumps(s,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(s,indent=2,ensure_ascii=False))
