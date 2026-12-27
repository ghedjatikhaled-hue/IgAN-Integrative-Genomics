"""Re-audit archived statistics and recalculate descriptive integrated evidence scores.
No raw-count fitting; no outcome-based target replacement.
"""
from pathlib import Path
import json,itertools
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

P=Path(__file__).resolve().parent; I=P/'inputs'; O=P/'outputs';O.mkdir(exist_ok=True)
def load(name,**kw):return pd.read_csv(I/name,**kw)
def bh(v):
    v=np.asarray(v,float); ok=np.isfinite(v);x=false_discovery_control(np.where(ok,v,1.0),method='bh');x[~ok]=np.nan;return x
def rank(v):
    return pd.Series(v).rank(ascending=False,method='min').astype(int).to_numpy()
def signconsistent(vals):
    a=np.array(vals,float)
    return np.isfinite(a).all(axis=-1)&((a>0).all(axis=-1)|(a<0).all(axis=-1))
def jsdump(name,x):
    (O/name).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
# 1. Full formal bulk and common 26
s6=load('historical_26_candidate_registry.csv').set_index('candidate_gene')
bulk=load('target_selection_and_bulk_audit.csv').set_index('candidate_gene')
old=load('historical_six_candidate_evidence_matrix.csv').set_index('candidate_gene')
genes=old.index.tolist()
assert len(s6)==26 and len(old)==6 and set(genes)=={'ITGAX','CFH','LYN','TNFSF15','ETS1','CARD9'}
assert set(s6.index)<set(bulk.index) and 'TNFRSF25' not in s6.index
qcols=['padj_G_revised46','FDR_G_revised46','padj_T_revised46','FDR_T_revised46']
ecols=['log2FoldChange_shrunk_G_revised46','logFC_G_revised46','log2FoldChange_shrunk_T_revised46','logFC_T_revised46']
q=bulk[qcols].to_numpy(float); e=bulk[ecols].to_numpy(float)
sig=np.isfinite(q)&(q<.05); tested=np.isfinite(q).sum(1)
assert np.all((q[np.isfinite(q)]>=0)&(q[np.isfinite(q)]<=1))
strong=sig.all(1)&signconsistent(e)
assert np.array_equal(strong,bulk.strict_revised46.eq(True).values)
bulk['bulk_FDR_tests_available']=tested
bulk['bulk_number_significant_FDR05']=sig.sum(1)
bulk['bulk_status']=np.select([strong,sig.any(1),tested==0],['STRONG_FOUR_TEST_SAME_DIRECTION','PARTIAL_ONE_OR_MORE_TESTS','NOT_MAPPED_OR_UNTESTABLE'],default='NO_FORMAL_FDR05')
bulk['bulk_score']=np.where(strong,2,np.where(sig.any(1),1,np.where(tested==0,np.nan,0)))
bulk.to_csv(O/'bulk_all_candidates_audit.csv')
b26=s6[['rank','gene_id','locus','score_genetics_0_4','score_qtl_0_2','highest_expression_cell_type','detection_fraction_top_cell_type','formal_bulk_support']].join(bulk[['stage11A_seven','stage11C_six','bulk_status','bulk_score','bulk_FDR_tests_available','bulk_number_significant_FDR05']+qcols+ecols])
def localization(v):
    return np.where(v.isna(),np.nan,np.where(v>=.5,1,np.where(v>=.1,.5,0)))
b26['localization_score']=localization(b26.detection_fraction_top_cell_type)
b26['genetics_component']=b26.score_genetics_0_4/3
b26['qtl_component']=b26.score_qtl_0_2/3
common=['bulk_score','localization_score','genetics_component','qtl_component']
assert (b26[['genetics_component','qtl_component']].sum(1)<=2+1e-12).all()
b26['common_four_complete']=b26[common].notna().all(1)
b26['available_components']=b26[common].notna().sum(1)
b26['common_four_lower_bound_0_5']=b26[common].fillna(0).sum(1)
b26['rank_lower_bound_all26']=rank(b26.common_four_lower_bound_0_5)
b26['rank_complete_candidates_only']=np.nan
c=b26.common_four_complete
b26.loc[c,'rank_complete_candidates_only']=rank(b26.loc[c,'common_four_lower_bound_0_5'])
b26=b26.sort_values('common_four_lower_bound_0_5',ascending=False,kind='stable')
b26.to_csv(O/'common_four_component_26_candidate_audit.csv')
# 2. Progression contrast archived full model results (not selected merged subset)
prD=load('GSE210098_DESeq2_results.csv.gz').set_index('gene_id')
prE=load('GSE210098_edgeR_results.csv.gz').set_index('gene_id')
prM=load('GSE210098_DESeq2_edgeR_merged.csv.gz').set_index('gene_id')
group_counts=load('GSE210098_group_counts.csv')
assert group_counts.group.is_unique and dict(zip(group_counts.group,group_counts.n))=={'Non-progressor':9,'Progressor':8}
assert prD.index.is_unique and prE.index.is_unique and prM.index.is_unique
cross=prD[['log2FoldChange_shrunk','pvalue','padj']].join(prE[['logFC','PValue','FDR']],how='inner')
assert set(cross.index)==set(prM.index)
assert np.allclose(cross.loc[prM.index,'padj'],prM.padj,equal_nan=True)
assert np.allclose(cross.loc[prM.index,'FDR'],prM.FDR,equal_nan=True)
pDs=int((prD.padj<.05).sum());pEs=int((prE.FDR<.05).sum());pStrict=int(((cross.padj<.05)&(cross.FDR<.05)&signconsistent(cross[['log2FoldChange_shrunk','logFC']])).sum())
assert (pDs,pEs,pStrict)==(95,0,0)
rho=float(prM[['log2FoldChange_shrunk','logFC']].corr(method='spearman').iloc[0,1])
assert np.isclose(rho,float(load('GSE210098_analysis_summary.csv').spearman_logFC.iloc[0]))
pr=bulk.loc[genes,['gene_id']].join(prD[['log2FoldChange_shrunk','pvalue','padj']],on='gene_id').join(prE[['logFC','PValue','FDR']],on='gene_id')
pr['strict_both_FDR05']=(pr.padj<.05)&(pr.FDR<.05)&signconsistent(pr[['log2FoldChange_shrunk','logFC']])
pr['interpretation']=np.where(pr[['padj','FDR']].isna().all(1),'NOT_TESTED',np.where(pr.strict_both_FDR05,'BOTH_FDR05',np.where((pr.padj<.05)|(pr.FDR<.05),'ONE_METHOD_FDR05_ONLY','NO_FORMAL_FDR05')))
pr.to_csv(O/'GSE210098_core6_progression_audit.csv')
jsdump('GSE210098_audit_summary.json',dict(n_progressor=8,n_non_progressor=9,DESeq2_tested_rows=len(prD),edgeR_tested_rows=len(prE),common_rows=len(cross),DESeq2_FDR05=pDs,edgeR_FDR05=pEs,both_strict_FDR05=pStrict,spearman_lfc=rho))
# 3. Severity audit from actual values
sev=load('severity_target_cell_class_model_results.csv')
oldsev=load('historical_severity_target_conclusions.csv').set_index('gene_symbol')
assert len(sev)==56 and sev.groupby('gene_symbol').size().eq(8).all() and not sev[['gene_symbol','broad_cell_class']].duplicated().any()
v=sev[['edgeR_log2FC','DESeq2_log2FC']].to_numpy(float);pc=sev[['edgeR_PValue','DESeq2_PValue']].to_numpy(float);qc=sev[['edgeR_genomewide_FDR','DESeq2_genomewide_padj']].to_numpy(float)
test=np.isfinite(v).all(1)&sev.edgeR_tested.eq(True)&sev.DESeq2_tested.eq(True)
same=test&signconsistent(v)
direction=np.where(sev.expected_IgAN_direction.eq('Up'),1,-1)
matches=same&(np.sign(v[:,0])==direction)
reverse=same&(np.sign(v[:,0])==-direction)
nom=same&np.isfinite(pc).all(1)&(pc<.05).all(1)
joint=same&np.isfinite(qc).all(1)&(qc<.05).all(1)
one=same&(np.isfinite(qc)&(qc<.05)).any(1)
sev['actual_both_method_effect_testable']=test
sev['actual_methods_same_nonzero_direction']=same
sev['actual_matches_frozen_disease_direction']=matches
sev['actual_reverses_frozen_disease_direction']=reverse
sev['actual_nominal_both_p_lt05_same_direction']=nom
sev['actual_both_genomewide_FDR05_same_direction']=joint
sev['actual_nominal_same_direction_match_and_at_least_one_genomewide_FDR05']=nom&matches&one
sev['BH_all56_edgeR']=bh(sev.edgeR_PValue);sev['BH_all56_DESeq2']=bh(sev.DESeq2_PValue)
sev['both_BH_all56_same_direction']=same&(sev.BH_all56_edgeR<.05)&(sev.BH_all56_DESeq2<.05)
sev['category_nominal_discrepancy']=(sev.confirmation_category=='NOMINAL_BOTH_METHODS')&~nom
sev.to_csv(O/'GSE286911_56_test_statistical_audit.csv',index=False)
sr=[]
for g,a in sev.groupby('gene_symbol',sort=True):
    t=a.actual_both_method_effect_testable
    sig=a.actual_both_genomewide_FDR05_same_direction
    mt=a.actual_matches_frozen_disease_direction; rev=a.actual_reverses_frozen_disease_direction
    n=a.actual_nominal_both_p_lt05_same_direction
    pp=a.actual_nominal_same_direction_match_and_at_least_one_genomewide_FDR05
    full=int((sig&mt).sum());part=int(pp.sum());rv=int((sig&rev).sum())
    contrib=1. if full else .5 if part else 0. if t.any() else np.nan
    status='ROBUST_SAME_DIRECTION_SEVERITY' if full else 'PARTIAL_SAME_DIRECTION_SEVERITY' if part else 'ROBUST_SEVERITY_REVERSAL_CONTEXT_ONLY' if rv else 'NO_CONCLUSIVE_SAME_DIRECTION_SUPPORT' if t.any() else 'NOT_ROBUSTLY_TESTABLE'
    sr.append({'candidate_gene':g,'both_effects_testable':int(t.sum()),'same_direction_methods':int(a.actual_methods_same_nonzero_direction.sum()),'actual_nominal_both':int(n.sum()),'nominal_same_disease_direction':int((n&mt).sum()),'nominal_opposite_disease_direction':int((n&rev).sum()),
               'actual_both_genomewide_FDR05':int(sig.sum()),'both_FDR05_same_disease_direction':full,'both_FDR05_opposite_disease_direction':rv,'partial_nominal_with_one_method_FDR05':part,'both_BH_all56':int(a.both_BH_all56_same_direction.sum()),'frozen_nominal_both':int(oldsev.loc[g,'nominal_both_methods']),'frozen_label':oldsev.loc[g,'stage11A5_conclusion'],'revised_status':status,'severity_score_evidence':contrib})
sr=pd.DataFrame(sr).set_index('candidate_gene')
sr['nominal_count_difference_actual_minus_frozen']=sr.actual_nominal_both-sr.frozen_nominal_both
sr.to_csv(O/'GSE286911_target_context_summary.csv')
# 4. Core domain evidence: keep distinct archived null/not-testable.
m=old[['stage11C_rank','stage11C_priority','highest_expression_cell_type','detection_fraction_top_cell_type','confirmatory_pseudobulk_cell_type','pseudobulk_status','pseudobulk_DESeq2_lfc','pseudobulk_DESeq2_fdr','pseudobulk_edgeR_lfc','pseudobulk_edgeR_fdr','score_genetics_0_4','score_qtl_0_2','published_qtl_context','external_severity_context_score_0_1','secondary_kidney_coloc_score_0_1','evidence_convergence_score_0_8']].copy()
m=m.join(bulk[['gene_id','bulk_score','bulk_status','bulk_FDR_tests_available']+qcols+ecols])
m=m.join(sr[['revised_status','severity_score_evidence','both_effects_testable','actual_nominal_both','both_FDR05_same_disease_direction','both_FDR05_opposite_disease_direction','partial_nominal_with_one_method_FDR05']].rename(columns={'revised_status':'severity_status'}))
m['localization_score']=localization(m.detection_fraction_top_cell_type)
pbq=m[['pseudobulk_DESeq2_fdr','pseudobulk_edgeR_fdr']];pbe=m[['pseudobulk_DESeq2_lfc','pseudobulk_edgeR_lfc']]
pbtest=pbq.notna().sum(1);pbsig=pbq.lt(.05).sum(1);pbconcord=signconsistent(pbe)
m['pseudobulk_evidence_score']=np.where(pbtest==0,np.nan,np.where((pbsig==2)&pbconcord,1,np.where((pbsig==1)&(pbconcord|(pbe.notna().sum(1)==1)),.5,0)))
m['pseudobulk_evidence_status']=np.where(pbtest==0,'UNTESTED_OR_FDR_UNAVAILABLE',np.where(m.pseudobulk_evidence_score.gt(0),'FORMAL_FDR_SUPPORT','TESTED_NO_FORMAL_FDR_SUPPORT'))
m['genetics_QTL_score']=np.minimum(2,(m.score_genetics_0_4+m.score_qtl_0_2)/3)
ext=load('cross_cohort_core6_evidence.csv').set_index('gene')
b2=load('GSE93798_CORE6_results.csv').set_index('gene_symbol')
b2adj=load('GSE93798_adjusted_sensitivity.csv').query("model=='shared_title_stratum' and name!='STRICT_848'").set_index('name')
assert set(b2.index)==set(b2adj.index)==set(ext.index)==set(genes)
assert np.allclose(ext.loc[genes,'GSE93798_full_q'],b2.loc[genes,'FDR_planned_family'])
assert np.allclose(ext.loc[genes,'GSE93798_shared_title_adjusted_q'],b2adj.loc[genes,'FDR_core6'])
m=m.join(ext)
Efull=m.GSE93798_full_effect; Eadj=m.GSE93798_shared_title_adjusted_effect
eq1=m.GSE93798_full_q;eq2=m.GSE93798_shared_title_adjusted_q
eavailable=np.isfinite(Efull)&np.isfinite(Eadj)&np.isfinite(eq1)&np.isfinite(eq2)
robust=eavailable&(Efull>0)&(Eadj>0)&(eq1<.05)&(eq2<.05)
compatible=eavailable&(Efull>0)&(Eadj>0)&(eq1<.05)&(eq2>=.05)
m['external_E_evidence']=np.where(~eavailable,np.nan,np.where(robust,1,np.where(compatible,.5,0)))
m['external_E_status']=np.select([~eavailable,robust,compatible],['NOT TESTABLE','MATCHING_DIRECTION_FDR_ROBUST','MATCHING_DIRECTION_FULL_FDR_ADJUSTED_INCONCLUSIVE'],default='NO_SUPPORT_OR_OPPOSITE_CONTEXT_REPORT_SEPARATELY')
m['proxy_coloc_status']='EXCLUDED_HEMATURIA_PROXY_NOT_IgAN_SPECIFIC'
m['severity_reversal_flag']=m.both_FDR05_opposite_disease_direction>0
m['pseudobulk_available']=m.pseudobulk_evidence_score.notna();m['severity_available']=m.severity_score_evidence.notna()
# evidence raw NA distinct from contributions
m['bulk_contribution']=m.bulk_score.fillna(0)
m['localization_contribution']=m.localization_score.fillna(0)
m['pseudobulk_contribution']=m.pseudobulk_evidence_score.fillna(0)
m['severity_contribution']=m.severity_score_evidence.fillna(0)
m['genetics_contribution']=m.genetics_QTL_score.fillna(0)
m['external_contribution']=m.external_E_evidence.fillna(0)
B=m.bulk_contribution.to_numpy();L=m.localization_contribution.to_numpy();PB=m.pseudobulk_contribution.to_numpy();S=m.severity_contribution.to_numpy();G=m.genetics_contribution.to_numpy();E=m.external_contribution.to_numpy()
alpha=2/3
m['expression_discovery_component']=alpha*B;m['expression_supplemental_component']=(1-alpha)*2*E
m['expression_group_contribution']=m.expression_discovery_component+m.expression_supplemental_component
D=['expression_group_contribution','localization_contribution','pseudobulk_contribution','severity_contribution','genetics_contribution']
maxima=np.array([2,1,1,1,2],float)
Z=m[D].to_numpy();assert np.all(Z>=0) and np.all(Z<=maxima+1e-12)
m['primary_score_0_7']=Z.sum(1);m['primary_rank']=rank(m.primary_score_0_7)
m['primary_supporting_groups']=(Z>0).sum(1)
m['descriptive_tier']=np.select([(m.primary_score_0_7>=4.5-1e-12)&(m.primary_supporting_groups>=3),(m.primary_score_0_7>=3-1e-12)&(m.primary_supporting_groups>=3)],['A','B'],default='C')
m['corrected_baseline_no_external_0_7']=B+L+PB+S+G;m['baseline_rank']=rank(m.corrected_baseline_no_external_0_7)
m['historical_without_proxy_0_7']=old.evidence_convergence_score_0_8-old.secondary_kidney_coloc_score_0_1
m['additive_external_sensitivity_0_8']=B+L+PB+S+G+E;m['additive_rank']=rank(m.additive_external_sensitivity_0_8)
m['strict_external_0_7']=alpha*B+(1-alpha)*2*np.where(robust,1,0)+L+PB+S+G;m['strict_external_rank']=rank(m.strict_external_0_7)
m['common_four_no_severity_or_external_0_5']=B+L+G
m['common_four_rank_within_six']=rank(m.common_four_no_severity_or_external_0_5)
# verify the original score, exact stored components independently from source frozen fields
old_rebuilt=old.bulk_score_0_2+old.cell_localization_score_0_1+old.single_cell_pseudobulk_score_0_1+old.external_severity_context_score_0_1+np.minimum(2,(old.score_genetics_0_4+old.score_qtl_0_2)/3)+old.secondary_kidney_coloc_score_0_1
assert np.allclose(old_rebuilt,old.evidence_convergence_score_0_8,rtol=0,atol=1e-10)
m['historical_score_recalculated_0_8']=old_rebuilt
m.sort_values('primary_rank').to_csv(O/'primary_evidence_matrix.csv')
compare=['stage11C_rank','historical_score_recalculated_0_8','historical_without_proxy_0_7','corrected_baseline_no_external_0_7','baseline_rank','primary_score_0_7','primary_rank','primary_supporting_groups','descriptive_tier','strict_external_0_7','strict_external_rank','additive_external_sensitivity_0_8','additive_rank','common_four_no_severity_or_external_0_5','common_four_rank_within_six']
m[compare].sort_values('primary_rank').to_csv(O/'score_rank_comparison.csv')
# explicit per-domain ledger with source fields, missing statuses
rows=[]
for g,r in m.iterrows():
    bases=[
      ('grouped_renal_expression',2,r.expression_group_contribution,'B='+str(r.bulk_score)+'; E='+str(r.external_E_evidence)+'; 2/3 discovery + 1/3 supplemental, group capped at 2',r.bulk_status+'; '+r.external_E_status,'Discovery formal FDRs and supplemental GSE93798; GSE116626 zero contribution'),
      ('cell_localization',1,r.localization_contribution,'detection='+str(r.detection_fraction_top_cell_type)+'; cell='+str(r.highest_expression_cell_type),'AVAILABLE_DESCRIPTIVE' if pd.notna(r.localization_score) else 'MISSING','GSE127136 frozen cell-context mapping'),
      ('donor_pseudobulk',1,r.pseudobulk_contribution,'DESeq2_FDR='+str(r.pseudobulk_DESeq2_fdr)+'; edgeR_FDR='+str(r.pseudobulk_edgeR_fdr),r.pseudobulk_evidence_status,'GSE127136 archived donor pseudobulk'),
      ('pooled_severity_context',1,r.severity_contribution,'nominal both='+str(r.actual_nominal_both)+'; both FDR same='+str(r.both_FDR05_same_disease_direction)+'; both FDR reversal='+str(r.both_FDR05_opposite_disease_direction),r.severity_status,'GSE286911 p/FDR test-level re-tabulation'),
      ('published_genetics_QTL',2,r.genetics_contribution,'historical genetics='+str(r.score_genetics_0_4)+'; QTL='+str(r.score_qtl_0_2),'AVAILABLE_PRIOR_NOT_NEW_VALIDATION','Frozen Stage6/11C literature review'),
      ('proxy_colocalization_excluded',0,0,'phenotype unsuitable for IgAN-specific inference','EXCLUDED_NOT_NEGATIVE','GCST90018866 phenotype audit'),
    ]
    for d,mx,sc,basis,status,source in bases:rows.append(dict(gene=g,domain=d,maximum=mx,score_contribution=sc,evidence_basis=basis,status=status,source=source))
pd.DataFrame(rows).to_csv(O/'gene_domain_audit_ledger.csv',index=False)
# 5. Rank sensitivity
def score_scenario(name,score,denom,kind):
    return pd.DataFrame({'scenario':name,'type':kind,'candidate_gene':genes,'score':score,'theoretical_maximum':denom,'rank_min_shared_ties':rank(score),'rank_average_ties':pd.Series(score).rank(ascending=False,method='average')})
scs=[score_scenario('primary',Z.sum(1),7,'LODO')]
for j,d in enumerate(D):
    scs.append(score_scenario('omit_'+d,Z.sum(1)-Z[:,j],7-maxima[j],'LODO'))
scs.extend([score_scenario('discovery_only_expression',B+L+PB+S+G,7,'EXPRESSION_STRESS'),score_scenario('supplement_only_expression',2*E+L+PB+S+G,7,'EXPRESSION_STRESS'),score_scenario('strict_adjusted_E',m.strict_external_0_7,7,'RULE_STRESS')])
lodo=pd.concat(scs,ignore_index=True);lodo.to_csv(O/'leave_one_domain_out_and_expression_stress.csv',index=False)
lodor=lodo.query("type=='LODO'").groupby('candidate_gene').rank_min_shared_ties.agg(['min','max','median','mean'])
lodor.to_csv(O/'leave_one_domain_rank_summary.csv')
def mc_stats(score,name):
    # ranks with shared tie credit (continuous scores almost always untied)
    a=score[:,:,None];b=score[:,None,:]
    better=(b>a+1e-10).sum(2);equal=(np.abs(a-b)<=1e-10).sum(2)
    ar=better+(equal+1)/2
    t1=np.clip(1-better,0,equal)/equal;t2=np.clip(2-better,0,equal)/equal
    out=[]
    for j,g in enumerate(genes):
        rr=ar[:,j];out.append({'analysis':name,'candidate_gene':g,'N':len(score),'top1_pct':100*t1[:,j].mean(),'top2_pct_fractional':100*t2[:,j].mean(),'median_rank':float(np.median(rr)),'mean_rank':float(rr.mean()),'rank_min':float(rr.min()),'rank_max':float(rr.max()),'rank_2.5pct':float(np.quantile(rr,.025)),'rank_97.5pct':float(np.quantile(rr,.975))})
    i,j=genes.index('ITGAX'),genes.index('CFH')
    pair={'analysis':name,'N':len(score),'ITGAX_CFH_both_definite_top2_pct':float(100*((t2[:,i]==1)&(t2[:,j]==1)).mean()),'top2_boundary_tie_pct':float(100*((t2>0)&(t2<1)).any(1).mean())}
    pairs=[]
    for i,j in itertools.combinations(range(len(genes)),2):
        diff=score[:,i]-score[:,j];pairs.append({'analysis':name,'gene_A':genes[i],'gene_B':genes[j],'A_above_B_pct':100*(diff>1e-10).mean(),'B_above_A_pct':100*(diff<-1e-10).mean(),'ties_pct':100*(abs(diff)<=1e-10).mean()})
    assert np.isclose(t1.sum(1),1).all() and np.isclose(t2.sum(1),2).all()
    return out,pair,pairs
N=100000
def weight_mc(X,mx,seed=20261226):
    rng=np.random.default_rng(seed);w=rng.uniform(.5,1.5,(N,len(mx)))*mx;w=w/w.sum(1,keepdims=True)*mx.sum();return (X/mx)@w.T
mc=[];pair=[];pwise=[]
def collect(scores,name):
    r,p,q=mc_stats(scores,name);mc.extend(r);pair.append(p);pwise.extend(q)
collect(weight_mc(Z,maxima).T,'PRIMARY_WEIGHT_ONLY')
baseline=np.column_stack([B,L,PB,S,G])
collect(weight_mc(baseline,maxima).T,'CORRECTED_BASELINE_NO_EXTERNAL')
additive=np.column_stack([B,L,PB,S,G,E]);collect(weight_mc(additive,np.r_[maxima,1]).T,'ADDITIVE_EXTERNAL_STRESS')
strict=np.column_stack([alpha*B+(1-alpha)*2*robust.values.astype(float),L,PB,S,G])
collect(weight_mc(strict,maxima).T,'STRICT_EXTERNAL_WEIGHT_ONLY')
rng=np.random.default_rng(20261227)
w=rng.uniform(.5,1.5,(N,5))*maxima;w=w/w.sum(1,keepdims=True)*7
a=rng.uniform(.5,1.,N)[:,None];pe=rng.uniform(0,.5,N)[:,None];ps=rng.uniform(0,.5,N)[:,None]
ev=robust.values[None,:]+compatible.values[None,:]*pe
sv=np.where((S==.5)[None,:],ps,S[None,:])
expression=a*B+(1-a)*2*ev
score=w[:,0,None]*(expression/2)+w[:,1,None]*L+w[:,2,None]*PB+w[:,3,None]*sv+w[:,4,None]*(G/2)
collect(score,'JOINT_RULE_AND_WEIGHT_STRESS')
pd.DataFrame(mc).to_csv(O/'monte_carlo_rank_sensitivity.csv',index=False)
pd.DataFrame(pair).to_csv(O/'monte_carlo_top_pair_sensitivity.csv',index=False)
pd.DataFrame(pwise).to_csv(O/'monte_carlo_pairwise_order.csv',index=False)
grid=[]
for i,(al,ek,sk,rk) in enumerate(itertools.product([.5,2/3,.8,1.],[0,.5,1.],[0,.5,1.],[0,.5]),1):
    Ealt=robust.values.astype(float)+compatible.values.astype(float)*ek
    Salt=np.where(S==.5,sk,S)+m.severity_reversal_flag.values*rk
    score=al*B+(1-al)*2*Ealt+L+PB+Salt+G
    z=score_scenario('GRID_'+str(i),score,7,'GRID');z['discovery_share']=al;z['compatible_external_points']=ek;z['partial_severity_points']=sk;z['reversal_context_credit']=rk;grid.append(z)
grid=pd.concat(grid,ignore_index=True);grid.to_csv(O/'deterministic_rule_grid.csv',index=False)
# historical MC exact legacy file/seed and tie handling as archived, audit only
hist=load('weight_sensitivity_input_matrix.csv');g0=hist.candidate_gene.tolist();X=hist.iloc[:,1:].values;mx=np.array([2,1,1,1,2,1],float)
hist_stored=load('weight_sensitivity_summary.csv').set_index('candidate_gene')
rng=np.random.default_rng(20260808);weights=rng.uniform(.5,1.5,(N,6))*mx;weights=weights/weights.sum(1,keepdims=True)*8
scores=(X/mx@weights.T).T;order=np.argsort(-scores,axis=1,kind='stable');ranks=np.empty_like(order);ranks[np.arange(N)[:,None],order]=np.arange(1,7)
legacy=pd.DataFrame({'candidate_gene':g0,'top1_pct':100*(ranks==1).mean(0),'top2_pct':100*(ranks<=2).mean(0),'median_rank':np.median(ranks,axis=0),'mean_rank':ranks.mean(0),'rank_2.5pct':np.quantile(ranks,.025,axis=0),'rank_97.5pct':np.quantile(ranks,.975,axis=0)}).set_index('candidate_gene')
assert np.allclose(legacy.loc[hist_stored.index,hist_stored.columns],hist_stored,rtol=0,atol=1e-10)
legacy.to_csv(O/'historical_weight_simulation_exact_reproduction.csv')
jsdump('weight_sensitivity_settings.json',{'primary_weights':dict(zip(D,maxima.tolist())),'sum':7,'N_each':N,'weight_seed':20261226,'joint_seed':20261227,'multipliers':[.5,1.5],'external_discovery_share_primary':2/3,'joint_discovery_share':[.5,1.0],'joint_compatible_E':[0,.5],'joint_partial_severity':[0,.5],'rank_ties':'average rank + fractional top-k; exact historical legacy stable sort for reproduction only','interpretation':'frequencies across analyst-specified schemes, not probability of causality or statistical confidence intervals'})
# 6. Figures
ordered=m.sort_values('primary_rank').index
v=m.loc[ordered]
colors=['#236A92','#69A6C4','#4E9477','#B29257','#AA6A37','#7868A3']
fig,ax=plt.subplots(figsize=(9,4.7));labels=['Discovery bulk (group)','Supplemental validation (group)','Localization','Donor pseudobulk','Severity context','Published genetics/QTL']
columns=['expression_discovery_component','expression_supplemental_component','localization_contribution','pseudobulk_contribution','severity_contribution','genetics_contribution']
left=np.zeros(len(v))
for col,label,color in zip(columns,labels,colors):
    values=v[col].values
    ax.barh(np.arange(len(v)),values,left=left,color=color,label=label,height=.64);left+=values
for i,total in enumerate(left):ax.text(total+.06,i,f'{total:.2f}',va='center',fontsize=10)
ax.set_yticks(np.arange(len(v)),v.index);ax.invert_yaxis();ax.set_xlim(0,7.1);ax.set_xlabel('Descriptive evidence score (theoretical maximum 7)');ax.set_title('IgAN • grouped expression and evidence contributions');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.19),ncol=2,frameon=False,fontsize=8);fig.tight_layout()
for extn in ['png','pdf']:fig.savefig(O/f'Figure4_evidence_components.{extn}',dpi=210,bbox_inches='tight')
plt.close(fig)
lo=lodo.query("type=='LODO'").pivot(index='candidate_gene',columns='scenario',values='rank_min_shared_ties')
scorder=['primary']+['omit_'+d for d in D];lo=lo.loc[ordered,scorder]
fig,ax=plt.subplots(figsize=(9,4.3));im=ax.imshow(lo,cmap='Blues_r',vmin=1,vmax=6,aspect='auto')
for i in range(len(lo)):
 for j in range(len(lo.columns)):ax.text(j,i,str(int(lo.iloc[i,j])),ha='center',va='center',color='white' if lo.iloc[i,j]<=2 else '#14202C',fontweight='bold')
ax.set_yticks(range(len(lo)),lo.index);ax.set_xticks(range(6),['Primary','Omit expression','Omit localization','Omit pseudobulk','Omit severity','Omit genetics'],rotation=28,ha='right');ax.set_title('Leave-one-domain-out rank • 1 = highest descriptive score');fig.colorbar(im,ax=ax,label='Rank',shrink=.8, ticks=range(1,7));fig.tight_layout()
for extn in ['png','pdf']:fig.savefig(O/f'Figure5_rank_stability.{extn}',dpi=210,bbox_inches='tight')
plt.close(fig)
mcdf=pd.DataFrame(mc);x=mcdf.query("analysis=='PRIMARY_WEIGHT_ONLY'").set_index('candidate_gene').loc[ordered];y=mcdf.query("analysis=='JOINT_RULE_AND_WEIGHT_STRESS'").set_index('candidate_gene').loc[ordered]
fig,ax=plt.subplots(figsize=(8.5,4.5));j=np.arange(len(v));ax.barh(j-.18,x.top2_pct_fractional,height=.33,label='Weight-only',color='#236A92');ax.barh(j+.18,y.top2_pct_fractional,height=.33,label='Joint rule + weight stress',color='#E39B50');ax.set_yticks(j,ordered);ax.invert_yaxis();ax.set_xlim(0,105);ax.set_xlabel('Top-two frequency across 100,000 schemes (%)');ax.set_title('Rank sensitivity • not probability of causality');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.19),ncol=2,frameon=False);fig.tight_layout()
for extn in ['png','pdf']:fig.savefig(O/f'FigureS6_weight_sensitivity.{extn}',dpi=210,bbox_inches='tight')
plt.close(fig)
summary={'core':m[compare].sort_values('primary_rank').reset_index().to_dict('records'),'bulk_strict_core':m.index[m.bulk_score==2].tolist(),'GSE210098_strict':pStrict,'severity_nominal_discrepancies':sev.loc[sev.category_nominal_discrepancy,['gene_symbol','broad_cell_class','edgeR_PValue','DESeq2_PValue']].to_dict('records'),'common26_complete':int(c.sum()),'different_primary_best':m.primary_rank.idxmin(),'n_grid_schemes':int(grid.scenario.nunique()),'grid_rank_range':{k:{'min':int(v['min']),'max':int(v['max'])} for k,v in grid.groupby('candidate_gene').rank_min_shared_ties.agg(['min','max']).to_dict('index').items()},'monte_carlo_pair':pair}
jsdump('evidence_scoring_summary.json',summary)
print(m[compare].sort_values('primary_rank').to_string())
print('\nSeverity audit:');print(sr.to_string())
print('\nProgression:');print(pr.to_string())
print('\nMonte Carlo:');print(pd.DataFrame(mc).query("analysis in ['PRIMARY_WEIGHT_ONLY','JOINT_RULE_AND_WEIGHT_STRESS']").to_string(index=False))
print('\nPair:');print(pd.DataFrame(pair).to_string(index=False))
print('\nCommon 26:');print(b26[['bulk_score','localization_score','genetics_component','qtl_component','common_four_lower_bound_0_5','rank_complete_candidates_only']].head(12).to_string())
