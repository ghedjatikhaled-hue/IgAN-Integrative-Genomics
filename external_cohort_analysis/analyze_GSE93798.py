"""Supplemental external glomerular assessment, predeclared in original project."""
from pathlib import Path
from io import StringIO
import csv,gzip,re,json
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent; F=P/'inputs'; I=F/'GSE93798'; O=P/'outputs'/'GSE93798'; O.mkdir(exist_ok=True)
def bh(p):
 p=np.asarray(p,float);valid=np.isfinite(p);x=np.where(valid,p,1.0);ix=np.argsort(x,kind='stable');q=np.empty_like(x);q[ix]=np.minimum(1,np.minimum.accumulate((x[ix]*len(x)/np.arange(1,len(x)+1))[::-1])[::-1]);q[~valid]=np.nan;return q
def read_matrix():
 fields={};lines=[];table=False;end=False
 with gzip.open(I/'GSE93798_series_matrix.txt.gz','rt') as g:
  for l in g:
   if l.startswith('!series_matrix_table_begin'):table=True;continue
   if l.startswith('!series_matrix_table_end'):end=True;break
   if table:lines.append(l)
   elif l.startswith('!Sample_'):
    r=next(csv.reader([l],delimiter='\t'));fields[r[0].removeprefix('!Sample_')]=r[1:]
 assert end
 x=pd.read_csv(StringIO(''.join(lines)),sep='\t',index_col=0)
 d=pd.DataFrame(fields).set_index('geo_accession')
 assert d.index.is_unique and x.index.is_unique and x.columns.is_unique and set(x.columns)==set(d.index)
 return d.loc[x.columns],x
md,X=read_matrix()
assert X.shape==(19764,42)
md['group']=md.source_name_ch1.map({'Kidney biopsy from human control':'Control','Kidney biopsy from human IgAN':'IgAN'})
assert md.group.value_counts().to_dict()=={'Control':22,'IgAN':20}
parsed=md.title.str.extract(r'\b([HS]\d+)_([MF])_(\d+)_(\d+)_(Con_L|IgAN)$'); assert parsed.notna().all().all()
parsed.columns=['subject_title_code','sex_title','age_title_numeric','title_stratum','title_group']
md=md.join(parsed);md.age_title_numeric=md.age_title_numeric.astype(int)
assert md.subject_title_code.is_unique and (md.title_group=='IgAN').equals(md.group=='IgAN')
assert (md.platform_id=='GPL22945').all()
md[['title','source_name_ch1','group','subject_title_code','sex_title','age_title_numeric','title_stratum','data_processing','supplementary_file']].to_csv(O/'sample_metadata.csv')
pd.crosstab(md.title_stratum,md.group).to_csv(O/'title_stratum_group_table.csv')
arch=set(pd.read_csv(F/'GSE175759_sample_registry.csv').sample_id)|set(pd.read_csv(F/'metadata_glomerular.csv').sample_id)|set(pd.read_csv(P/'outputs/sample_metadata.csv').iloc[:,0])
assert not(set(md.index)&arch)
lines=[];on=False;end=False
with open(I/'GPL22945_platform.soft',encoding='utf-8') as g:
 for l in g:
  if l.strip()=='!platform_table_begin':on=True;continue
  if l.strip()=='!platform_table_end':end=True;break
  if on:lines.append(l)
assert end
a=pd.read_csv(StringIO(''.join(lines)),sep='\t',dtype=str,keep_default_na=False)
a.ID=a.ID.str.strip();assert a.ID.is_unique
a=a.set_index('ID').reindex(X.index);a.Symbol=a.Symbol.str.strip();a.ENTREZ_GENE_ID=a.ENTREZ_GENE_ID.str.strip()
assert a.ENTREZ_GENE_ID.notna().all()
assert (a.ENTREZ_GENE_ID==pd.Series(a.index,index=a.index).str.removesuffix('_at')).all()
valid=a.Symbol.str.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*').fillna(False)&a.ENTREZ_GENE_ID.str.fullmatch(r'\d+').fillna(False)
cnt=a.loc[valid].groupby('Symbol').ENTREZ_GENE_ID.nunique()
reason=np.select([~valid,a.Symbol.isin(cnt[cnt>1].index),~np.isfinite(X).all(axis=1),X.std(axis=1,ddof=1)<=0],['unmapped_or_ambiguous','conflicting_Entrez','nonfinite','zero_variance'],default='eligible')
a['mapping_status']=reason;a.to_csv(O/'platform_probe_audit.csv.gz',compression={'method':'gzip','mtime':0})
ok=a.mapping_status=='eligible'
G=X.loc[ok].copy();G['symbol']=a.loc[ok,'Symbol'];G=G.groupby('symbol').median();G=G[G.std(axis=1,ddof=1)>0]
probes=a.loc[ok].groupby('Symbol').apply(lambda z:';'.join(z.index),include_groups=False)
f=pd.read_csv(F/'frozen_848_signed_Ensembl.csv').set_index('gene_id')
f43=pd.read_csv(F/'historical43_strict_genes.csv').set_index('gene_id')
h=pd.read_csv(F/'previous_699_formal_confirmation.csv.gz').set_index('ensembl_gene_id');h['direction']=np.where(h.log2FoldChange_shrunk_141>0,'up','down')
t=pd.read_csv(F/'target_selection_and_bulk_audit.csv');t=t[t.stage11C_six].copy().set_index('gene_id');t['gene_symbol']=t.candidate_gene;t['direction']='up'
sets={'STRICT_848':f,'STRICT_711':f43,'PRIOR_699':h,'PRIOR_699_STRICT_417':h[h.strict_both_methods_both_compartments],'CORE6':t}
maps={}
for k,v in sets.items():
 r=v[['gene_symbol','direction']].copy()
 dup=r.gene_symbol.notna()&r.gene_symbol.duplicated(keep=False)
 r['mapping_status']=np.select([r.gene_symbol.isna(),dup,~r.gene_symbol.isin(G.index)],['unmapped_archived_symbol','duplicate_symbol_across_IDs','not_eligible_GPL22945'],default='mapped')
 r['probe_ids']=r.gene_symbol.map(probes)
 r.to_csv(O/f'mapping_{k}.csv');maps[k]=r
assert maps['CORE6'].mapping_status.eq('mapped').all()
def scores(m):
 q=m.query("mapping_status=='mapped'");z=G.loc[q.gene_symbol].values
 return pd.Series((np.where(q.direction=='up',1,-1)[:,None]*(z-z.mean(1,keepdims=True))/z.std(1,ddof=1,keepdims=True)).mean(0),index=G.columns)
S=pd.DataFrame({k:scores(m) for k,m in maps.items() if k!='CORE6'})
S.join(md[['group','sex_title','age_title_numeric','title_stratum']]).to_csv(O/'signed_module_scores.csv')
case=(md.group=='IgAN').values;ref=~case
def welch(Y,c,r):
 v=np.asarray(Y,float);a=v[:,c];b=v[:,r];n=a.shape[1];m=b.shape[1]
 u=a.mean(1)-b.mean(1);s=a.var(1,ddof=1);t=b.var(1,ddof=1);var=s/n+t/m;se=np.sqrt(var)
 with np.errstate(divide='ignore',invalid='ignore'):
  df=var**2/((s/n)**2/(n-1)+(t/m)**2/(m-1));p=2*stats.t.sf(abs(u/se),df);crit=stats.t.ppf(.975,df);d=u/np.sqrt(((n-1)*s+(m-1)*t)/(n+m-2));dfp=n+m-2;g=d*np.exp(gammaln(dfp/2)-.5*np.log(dfp/2)-gammaln((dfp-1)/2))
 return pd.DataFrame(dict(n_case=n,n_control=m,effect=u,se=se,df=df,CI_low=u-crit*se,CI_high=u+crit*se,p=p,hedges_g=g))
def perm(y):
 rng=np.random.default_rng(20261226);v=np.asarray(y);n=case.sum();o=abs(v[case].mean()-v[ref].mean());k=20000
 p=0
 for _ in range(k):
  ix=rng.permutation(len(v));p+=abs(v[ix[:n]].mean()-v[ix[n:]].mean())>=o-1e-12
 return (p+1)/(k+1)
mod=welch(S.T,case,ref);mod['set']=S.columns;mod['permutation_p']=[perm(S[k]) for k in S.columns]
mod['FDR_historical']=np.nan;x=mod.set!='STRICT_848';mod.loc[x,'FDR_historical']=bh(mod.loc[x,'p']);mod.to_csv(O/'module_results.csv',index=False)
gw=welch(G.values,case,ref).set_index(G.index);gw['FDR_genomewide']=bh(gw.p);gw.to_csv(O/'genomewide_results.csv.gz',compression={'method':'gzip','mtime':0})
def testset(m):
 r=m.join(gw,on='gene_symbol');un=r.mapping_status!='mapped';r.loc[un,gw.columns]=np.nan;r['FDR_planned_family']=bh(r.p)
 r['direction_match']=np.where(~un,np.sign(r.effect)==np.where(r.direction=='up',1,-1),None)
 r['classification']=np.select([un,r.p.isna(),(r.FDR_planned_family<.05)&(r.direction_match==True),(r.FDR_planned_family<.05)&(r.direction_match==False)],['UNMAPPED','NOT_TESTABLE','SAME_DIRECTION_FDR05','OPPOSITE_DIRECTION_FDR05'],default='INCONCLUSIVE')
 return r
core=testset(maps['CORE6']);sig=testset(maps['STRICT_848']);core.to_csv(O/'CORE6_results.csv');sig.to_csv(O/'STRICT_848_results.csv')
symbols=core.gene_symbol.tolist();Y=np.vstack([S.STRICT_848,G.loc[symbols].values]);names=['STRICT_848']+symbols
def adjust(mode,c,r,stratum=False):
 keep=c|r;d=md.loc[keep];x=np.column_stack([np.ones(len(d)),c[keep].astype(float),d.sex_title.eq('M').astype(float),d.age_title_numeric-d.age_title_numeric.mean()])
 if stratum:x=np.column_stack([x,pd.get_dummies(d.title_stratum,drop_first=True,dtype=float).to_numpy()])
 rank=np.linalg.matrix_rank(x)
 info=dict(model=mode,n_case=int(c.sum()),n_control=int(r.sum()),rank=int(rank),columns=x.shape[1],status='OK')
 if rank<x.shape[1]:info['status']='NONIDENTIFIABLE';return None,info
 inv=np.linalg.inv(x.T@x);hh=np.diag(x@inv@x.T);assert (hh<1).all()
 yy=Y[:,keep];beta=yy@x@inv;e=beta[:,1];res=yy-beta@x.T;se=np.sqrt(((res/(1-hh))**2)@((x@inv[:,1])**2));df=len(d)-rank;p=2*stats.t.sf(abs(e/se),df);crit=stats.t.ppf(.975,df)
 o=pd.DataFrame(dict(name=names,model=mode,effect=e,se=se,df=df,CI_low=e-crit*se,CI_high=e+crit*se,p=p,FDR_core6=[np.nan,*bh(p[1:])]))
 return o,info
common=set(md.loc[case,'title_stratum'])&set(md.loc[ref,'title_stratum']);shared=md.title_stratum.isin(common).values
out=[];inf=[]
for mode,c,r,st in [('sex_age_title',case,ref,False),('sex_age_title_stratum',case,ref,True),('shared_title_stratum',case&shared,ref&shared,True)]:
 d,info=adjust(mode,c,r,st);inf.append(info)
 if d is not None:out.append(d)
pd.DataFrame(inf).to_csv(O/'model_audit.csv',index=False);adj=pd.concat(out,ignore_index=True);adj.to_csv(O/'adjusted_sensitivity.csv',index=False)
# No selected deletion; iterate all 20 case omissions.
loo=[]
for k in np.flatnonzero(case):
 c=case.copy();c[k]=False
 # recompute module z-scaling within retained data without the omitted case.
 q=maps['STRICT_848'].query("mapping_status=='mapped'");z=G.loc[q.gene_symbol].values;ret=c|ref
 z0=z[:,ret];zz=(z0-z0.mean(1,keepdims=True))/z0.std(1,ddof=1,keepdims=True)
 modscore=(zz*np.where(q.direction=='up',1,-1)[:,None]).mean(0)
 yy=np.vstack([modscore,G.loc[symbols].values[:,ret]])
 d=welch(yy,c[ret],ref[ret]);d['omitted_GSM']=md.index[k];d['name']=names;d['FDR_core6']=[np.nan,*bh(d.p.iloc[1:])];loo.append(d)
loo=pd.concat(loo,ignore_index=True);loo.to_csv(O/'leave_one_IgAN_out.csv',index=False)
# independently check Welch numerical agreement with scipy.
for name in symbols:
 z=G.loc[name].values;test=stats.ttest_ind(z[case],z[ref],equal_var=False);assert np.isclose(test.pvalue,core.loc[core.gene_symbol==name,'p'].item())
q=loo.groupby('name').agg(effect_min=('effect','min'),effect_max=('effect','max'),p_min=('p','min'),p_max=('p','max'),fdr_max=('FDR_core6','max'));q.to_csv(O/'leave_one_summary.csv')
# supplemental figures
fig,ax=plt.subplots(figsize=(6.5,4.6));rng=np.random.default_rng(20261226)
for j,gr in enumerate(['Control','IgAN']):
 v=S.loc[md.group==gr,'STRICT_848'];ax.scatter(j+rng.uniform(-.09,.09,len(v)),v,s=30,alpha=.75,color=['#C4772F','#12678C'][j]);ax.hlines(v.mean(),j-.2,j+.2,color='#222',lw=2)
ax.set_xticks([0,1],['Control (22)','IgAN (20)']);ax.set_ylabel('Frozen signed module score');ax.set_title('GSE93798 • supplemental glomerular cohort');fig.tight_layout();fig.savefig(O/'module_score.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.5));v=core.sort_values('gene_symbol');yy=np.arange(len(v));z=adj.query("model=='shared_title_stratum'").set_index('name').reindex(v.gene_symbol)
ax.axvline(0,ls='--',color='#777');ax.errorbar(v.effect,yy-.12,xerr=[v.effect-v.CI_low,v.CI_high-v.effect],fmt='o',color='#12678C',label='All deposited samples');ax.errorbar(z.effect,yy+.12,xerr=[z.effect-z.CI_low,z.CI_high-z.effect],fmt='s',color='#C4772F',label='Shared title strata, sex and age proxy');ax.set_yticks(yy,v.gene_symbol);ax.invert_yaxis();ax.set_xlabel('Difference in submitted log2 expression (95% CI)');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.18),ncol=1,frameon=False,fontsize=8);ax.set_title('Six fixed targets • supplemental cohort');fig.tight_layout();fig.savefig(O/'core6_forest.png',dpi=180,bbox_inches='tight');plt.close(fig)
summary={'samples':md.group.value_counts().to_dict(),'probe_count':len(X),'eligible_probe_count':int(ok.sum()),'mapped_gene_count':len(G),'missing_expression_values':int(X.isna().sum().sum()),'coverage':{k: m.mapping_status.value_counts().to_dict() for k,m in maps.items()},'shared_title_strata':sorted(common),'shared_n_IgAN':int((case&shared).sum()),'shared_n_control':int((ref&shared).sum()),'strict_classification':sig.classification.value_counts().to_dict(),'strict_same_direction':int((sig.direction_match==True).sum()),'core_classification':core.classification.value_counts().to_dict()}
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2));print(mod[['set','effect','CI_low','CI_high','p','permutation_p','FDR_historical']].to_string(index=False));print(core[['gene_symbol','effect','CI_low','CI_high','p','FDR_planned_family','classification']].to_string());print(adj.to_string(index=False));print(q.to_string())
