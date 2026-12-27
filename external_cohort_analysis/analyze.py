"""Reproducible GSE116626 external-cohort evaluation; frozen discovery audit targets, no outcome tuning."""
from pathlib import Path
from io import StringIO
import gzip,csv,json,re,hashlib
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

P=Path(__file__).resolve().parent; I=P/'inputs'; O=P/'outputs'; O.mkdir(exist_ok=True)
SEED=20261226
def bh(p,planned=None):
    p=np.asarray(p,float); ok=np.isfinite(p)
    x=np.where(ok,p,1.0); n=len(x) if planned is None else planned
    order=np.argsort(x,kind='stable')
    q=np.empty_like(x); q[order]=np.minimum(1,np.minimum.accumulate((x[order]*n/np.arange(1,len(x)+1))[::-1])[::-1])
    q[~ok]=np.nan
    return q
def read_series(path):
    fields={}; chars=[]; lines=[]
    with gzip.open(path,'rt',encoding='utf-8') as f:
        in_table=False; end=False
        for l in f:
            if l.startswith('!series_matrix_table_begin'):in_table=True;continue
            if l.startswith('!series_matrix_table_end'):end=True;break
            if in_table:lines.append(l);continue
            if l.startswith('!Sample_'):
                r=next(csv.reader([l],delimiter='\t'))
                if r[0]=='!Sample_characteristics_ch1':chars.append(r[1:])
                else:fields[r[0].removeprefix('!Sample_')]=r[1:]
    assert end
    md=pd.DataFrame(fields).set_index('geo_accession')
    for j,c in enumerate(chars):md[f'characteristic_{j+1}']=c
    x=pd.read_csv(StringIO(''.join(lines)),sep='\t',index_col=0)
    assert md.index.is_unique and x.index.is_unique and x.columns.is_unique
    assert set(x.columns)==set(md.index)
    return md.loc[x.columns],x
md,X=read_series(I/'GSE116626_series_matrix.txt.gz')
assert X.shape==(29366,81),X.shape
groupmap={'minimal_lesion_IgAN':'minimal','active_lesion_IgAN':'active','chronic_lesion_IgAN':'chronic','MIXED_lesions_IgAN':'mixed','non IgAN GN':'GN','LD':'KLD'}
md['histology']=md.source_name_ch1.map(groupmap); assert md.histology.notna().all()
md['group']=md.histology.replace(dict.fromkeys(['minimal','active','chronic','mixed'],'IgAN'))
md['sex']=md.characteristic_1.str.split(':').str[-1].str.strip().str.upper()
assert set(md.sex)=={'M','F'}
md['slide']=md.description.str.rsplit('_',n=1).str[0]
assert md.description.is_unique
assert md.histology.value_counts().to_dict()=={'minimal':22,'GN':22,'chronic':12,'mixed':10,'active':8,'KLD':7}
assert (md.platform_id=='GPL14951').all()
assert (md.characteristic_2.str.contains('IgAN patient',regex=False)==(md.group=='IgAN')).all()
assert set(md.loc[md.group=='KLD','slide']).isdisjoint(set(md.loc[md.group!='KLD','slide']))
# Avoid shipping submitter contact information, which is not needed for analysis.
md[['title','source_name_ch1','histology','group','sex','description','slide','platform_id','characteristic_1','characteristic_2','characteristic_3','characteristic_4','data_processing']].to_csv(O/'sample_metadata.csv')
pd.crosstab(md.slide,md.group).to_csv(O/'slide_by_group.csv')
pd.crosstab(md.slide,md.histology).to_csv(O/'slide_by_histology.csv')
pd.crosstab(md.sex,md.group).to_csv(O/'sex_by_group.csv')
arch=set(pd.read_csv(I/'GSE175759_sample_registry.csv').sample_id)|set(pd.read_csv(I/'metadata_glomerular.csv').sample_id)
assert not (arch&set(md.index))
# exact raw mapping by array description and probe ID
raw=pd.read_csv(I/'GSE116626_non_normalized.txt.gz',sep='\t',index_col=0)
assert raw.index.is_unique and set(raw.index)==set(X.index)
dcols=[f'{s}.Detection Pval' for s in md.description]
assert set(dcols)<=set(raw.columns)
det=raw.loc[X.index,dcols].copy();det.columns=X.columns
assert ((det>=0)&(det<=1)).all().all() and np.isfinite(det).all().all()
det_count=(det<.05).sum(axis=1)
det_count.to_csv(O/'probe_detection_counts.csv',header=['arrays_detection_p_lt_0_05'])
rawval=raw.loc[X.index,[f'{s}.AVG_Signal' for s in md.description]]
rawval.columns=X.columns
qc=pd.DataFrame({'group':md.group,'histology':md.histology,'slide':md.slide,'sex':md.sex,'normalized_missing':X.isna().sum(),
                 'normalized_min':X.min(),'normalized_median':X.median(),'normalized_max':X.max(),
                 'raw_median':rawval.median(),'detected_probes':(det<.05).sum()})
qc.to_csv(O/'sample_QC.csv')
# Use only human, exact single symbols and remove ambiguous platform mappings (multiple Entrez IDs or conflicting Entrez IDs for one symbol).
a=pd.read_csv(I/'GPL14951_platform_table.tsv.gz',sep='\t',dtype=str,keep_default_na=False,usecols=['ID','Species','Symbol','Entrez_Gene_ID','Source','RefSeq_ID','Source_Reference_ID'])
assert a.ID.is_unique
a=a.set_index('ID').reindex(X.index)
assert a.Species.notna().all()
symbol=a.Symbol.str.strip()
entrez=a.Entrez_Gene_ID.str.strip()
valid_symbol=symbol.str.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*').fillna(False)&~symbol.isin(['NA','NULL','NONE'])
valid_entrez=(entrez=='')|entrez.str.fullmatch(r'\d+').fillna(False)
# Source platform has no dedicated Ensembl gene ID column; reference fields do not provide validated ENSG for symbol-unmapped discovery IDs.
human=(a.Species=='Homo sapiens')
sym_entrez=pd.DataFrame({'symbol':symbol,'entrez':entrez})[human&valid_symbol&valid_entrez&(entrez!='')].groupby('symbol').entrez.nunique()
conflict=set(sym_entrez.index[sym_entrez>1])
finite=np.isfinite(X).all(axis=1); varying=X.std(axis=1,ddof=1)>0
reason=np.select([~human,~valid_symbol,~valid_entrez,symbol.isin(conflict),~finite,~varying],
 ['non-human/control','missing_or_ambiguous_symbol','ambiguous_entrez','conflicting_entrez_for_symbol','nonfinite','zero_variance'],default='eligible')
a['mapping_status']=reason;a['detection_count']=det_count;a['keep_detection_sensitivity']=(det_count>=7)&(reason=='eligible')
a.to_csv(O/'probe_mapping_audit.csv.gz',compression={'method':'gzip','mtime':0})
ok=a.mapping_status=='eligible'; dok=a.keep_detection_sensitivity
def collapse(mask):
    z=X.loc[mask].copy();z['symbol']=symbol.loc[mask];z=z.groupby('symbol',sort=True).median(numeric_only=True);return z[z.std(axis=1,ddof=1)>0]
G=collapse(ok);D=collapse(dok)
G.to_csv(O/'gene_normalized_median_expression.csv.gz',compression={'method':'gzip','mtime':0})
probe_sets=symbol[ok].groupby(symbol[ok]).apply(lambda v:';'.join(v.index))
probe_sets_D=symbol[dok].groupby(symbol[dok]).apply(lambda v:';'.join(v.index))
# Frozen gene-level IDs and directions, without recalibrating to external expression.
f=pd.read_csv(I/'frozen_848_signed_Ensembl.csv').set_index('gene_id')
assert len(f)==848 and f.index.is_unique and f.gene_symbol.dropna().is_unique and set(f.direction)=={'up','down'}
f43=pd.read_csv(I/'historical43_strict_genes.csv').set_index('gene_id')
h=pd.read_csv(I/'previous_699_formal_confirmation.csv.gz').set_index('ensembl_gene_id')
assert len(f43)==711 and len(h)==699
h['direction']=np.where(h.log2FoldChange_shrunk_141>0,'up','down')
assert h.all_four_effects_same_direction.all()
histsets={'STRICT_711':f43,'PRIOR_699':h,'PRIOR_699_STRICT_417':h[h.strict_both_methods_both_compartments]}
t=pd.read_csv(I/'target_selection_and_bulk_audit.csv')
t=t[t.stage11C_six].copy().set_index('gene_id')
t['gene_symbol']=t.candidate_gene
t['direction']='up'
assert len(t)==6 and all((t[c]>0).all() for c in ['log2FoldChange_shrunk_G_revised46','logFC_G_revised46','log2FoldChange_shrunk_T_revised46','logFC_T_revised46'])
sets={'STRICT_848':f,**histsets}
def mapset(frozen,mat,probes):
    r=frozen[['gene_symbol','direction']].copy()
    # no ambiguous duplicate symbols across IDs to avoid double counting a gene
    dupe=r.gene_symbol.notna() & r.gene_symbol.duplicated(keep=False)
    r['mapping_status']=np.select([r.gene_symbol.isna(),dupe,~r.gene_symbol.isin(mat.index)],['unmapped_archived_symbol','duplicate_symbol_across_IDs','not_eligible_on_GPL14951'],default='mapped')
    r['probe_ids']=r.gene_symbol.map(probes);r['n_probes']=r.probe_ids.fillna('').apply(lambda x:len(x.split(';')) if x else 0)
    return r
maps={k:mapset(v,G,probe_sets) for k,v in {**sets,'CORE6':t}.items()}
maps_D={k:mapset(v,D,probe_sets_D) for k,v in {**sets,'CORE6':t}.items()}
for k,m in maps.items():m.to_csv(O/f'mapping_{k}.csv')
for k,m in maps_D.items():m.to_csv(O/f'mapping_{k}_detection_sensitivity.csv')
def scores(mat,m):
    mm=m[m.mapping_status=='mapped']; assert len(mm)>0
    x=mat.loc[mm.gene_symbol].values
    signed=np.where(mm.direction=='up',1,-1)[:,None]*((x-x.mean(axis=1,keepdims=True))/x.std(axis=1,ddof=1,keepdims=True))
    return pd.Series(signed.mean(axis=0),index=mat.columns)
S=pd.DataFrame({k:scores(G,maps[k]) for k in sets})
SD=pd.DataFrame({k:scores(D,maps_D[k]) for k in sets})
S.join(md[['group','histology','slide','sex']]).to_csv(O/'signed_module_sample_scores.csv')
SD.join(md[['group','histology']]).to_csv(O/'signed_module_detection_sample_scores.csv')
def welch(Y,case,ref): # rows: genes or scores, columns in metadata order
    y=np.asarray(Y,float); x=y[:,case]; z=y[:,ref]
    n,m=x.shape[1],z.shape[1]
    a,b=x.mean(1),z.mean(1);v,w=x.var(1,ddof=1),z.var(1,ddof=1)
    diff=a-b; vv=v/n+w/m; se=np.sqrt(vv)
    with np.errstate(divide='ignore',invalid='ignore'):
        df=vv**2/((v/n)**2/(n-1)+(w/m)**2/(m-1))
        tstat=diff/se;p=2*stats.t.sf(abs(tstat),df);crit=stats.t.ppf(.975,df)
        pooled=np.sqrt(((n-1)*v+(m-1)*w)/(n+m-2))
        d=diff/pooled;dfp=n+m-2
        g=d*np.exp(gammaln(dfp/2)-.5*np.log(dfp/2)-gammaln((dfp-1)/2))
    return pd.DataFrame(dict(n_case=n,n_ref=m,mean_case=a,mean_ref=b,effect=diff,se=se,df=df,CI_low=diff-crit*se,CI_high=diff+crit*se,p=p,hedges_g=g))
def perm(y,case,ref,k=20000):
    v=np.asarray(y)[case|ref];n=case.sum();obs=abs(np.asarray(y)[case].mean()-np.asarray(y)[ref].mean());rng=np.random.default_rng(SEED)
    cnt=0
    for _ in range(k):
        ix=rng.permutation(len(v));d=abs(v[ix[:n]].mean()-v[ix[n:]].mean());cnt+=d>=obs-1e-12
    return (cnt+1)/(k+1)
def adj(Y,case,ref,slide=False):
    keep=case|ref;md1=md.loc[keep]; rows=np.flatnonzero(keep)
    design=np.column_stack([np.ones(len(rows)),case[keep].astype(float),(md1.sex=='M').astype(float)])
    if slide:
        dummies=pd.get_dummies(md1.slide,drop_first=True,dtype=float).to_numpy()
        design=np.column_stack([design,dummies])
    rank=np.linalg.matrix_rank(design)
    if rank<design.shape[1] or len(rows)<=rank or (slide and md1.slide.value_counts().min()<2):
        return None,dict(n=len(rows),rank=int(rank),columns=design.shape[1],status='NOT_IDENTIFIABLE_OR_SINGLETON_SLIDE')
    inv=np.linalg.inv(design.T@design);H=design@inv@design.T;hat=np.diag(H)
    if np.any(hat>=1-1e-10):return None,dict(n=len(rows),rank=int(rank),columns=design.shape[1],status='HC3_UNDEFINED_LEVERAGE')
    y=np.asarray(Y,float)[:,rows];B=y@design@inv;r=y-B@design.T
    v=(r/(1-hat))**2@((design@inv[:,1])**2)
    e=B[:,1];se=np.sqrt(v);df=len(rows)-rank
    with np.errstate(divide='ignore',invalid='ignore'):p=2*stats.t.sf(abs(e/se),df)
    return pd.DataFrame(dict(effect=e,se=se,df=df,CI_low=e-stats.t.ppf(.975,df)*se,CI_high=e+stats.t.ppf(.975,df)*se,p=p)),dict(n=len(rows),rank=int(rank),columns=design.shape[1],status='OK')
def gene_frame(mat,case,ref):
    g=welch(mat.values,case,ref).set_index(mat.index);g['FDR_genomewide']=bh(g.p);return g
def mapped_tests(m,gw,planned):
    r=m.join(gw,on='gene_symbol',how='left')
    un=r.mapping_status!='mapped'
    for c in gw.columns:r.loc[un,c]=np.nan
    r['FDR_planned_family']=bh(r.p,planned)
    sgn=np.where(r.direction=='up',1,-1);r['direction_match']=np.where(r.mapping_status=='mapped',np.sign(r.effect)==sgn,None)
    r['classification']=np.select([un,r.p.isna(),(r.FDR_planned_family<.05)&(r.direction_match==True),(r.FDR_planned_family<.05)&(r.direction_match==False)],['UNMAPPED','NOT_TESTABLE','SAME_DIRECTION_FDR05','OPPOSITE_DIRECTION_FDR05'],default='INCONCLUSIVE')
    return r
def masks(case,ref,field='group'):
    return (md[field]==case).values,(md[field]==ref).values
contrasts={'IgAN_vs_KLD':masks('IgAN','KLD'),'IgAN_vs_GN':masks('IgAN','GN'),
'active_vs_minimal':masks('active','minimal','histology'),
'chronic_vs_minimal':masks('chronic','minimal','histology'),
'mixed_vs_minimal':masks('mixed','minimal','histology')}
module_rows=[];gene_rows=[];detection_rows=[];adjust_rows=[];design_rows=[];coverage={}
for k,m in maps.items():
    coverage[k]={'planned':len(m),'mapped':int((m.mapping_status=='mapped').sum()),'mapping_status':m.mapping_status.value_counts().to_dict(),'detection_mapped':int((maps_D[k].mapping_status=='mapped').sum())}
for contrast,(case,ref) in contrasts.items():
    primary=contrast.startswith('IgAN_')
    names=list(S.columns) if primary else ['STRICT_848']
    w=welch(S[names].T,case,ref);w['set']=names;w['contrast']=contrast
    if primary:
        w['permutation_p']=[perm(S[n],case,ref) for n in names]
        w['FDR_historical_family']=np.nan
        sel=w['set']!='STRICT_848';w.loc[sel,'FDR_historical_family']=bh(w.loc[sel,'p'])
    module_rows.append(w)
    gw=gene_frame(G,case,ref)
    if primary:gw.to_csv(O/f'genomewide_{contrast}.csv.gz',compression={'method':'gzip','mtime':0})
    for k in ['CORE6','STRICT_848'] if primary else ['CORE6']:
        r=mapped_tests(maps[k],gw,len(maps[k]));r['contrast']=contrast;r['set']=k
        r.to_csv(O/f'{k}_{contrast}.csv');gene_rows.append(r.reset_index())
    if primary:
        wd=welch(SD[['STRICT_848']].T,case,ref);wd['set']='STRICT_848';wd['contrast']=contrast;wd['sensitivity']='detection_filter';detection_rows.append(wd)
        gwd=gene_frame(D,case,ref)
        for k in ['CORE6','STRICT_848']:
            r=mapped_tests(maps_D[k],gwd,len(maps_D[k]));r.to_csv(O/f'{k}_{contrast}_detection_sensitivity.csv')
        # HC3 sex-only and sex+slide audit; shared-slide secondary sensitivity.
        for mode,cc,rr,slide in [('sex',case,ref,False),('sex_slide',case,ref,True)]:
            targets=maps['CORE6'].query("mapping_status=='mapped'").gene_symbol.tolist()
            vals=np.vstack([S['STRICT_848'].values,G.loc[targets].values])
            df,diagnostic=adj(vals,cc,rr,slide);diagnostic.update(contrast=contrast,model=mode);design_rows.append(diagnostic)
            if df is not None:
                df['name']=['STRICT_848']+targets;df['contrast']=contrast;df['model']=mode
                df['FDR_core6']=np.nan;df.loc[df.name!='STRICT_848','FDR_core6']=bh(df.loc[df.name!='STRICT_848','p'],6)
                adjust_rows.append(df)
        # explicit primary nonidentifiable check plus within-shared-slide restriction in secondary
        common=set(md.loc[case,'slide'])&set(md.loc[ref,'slide'])
        if common:
            both=md.slide.isin(common).values; cc=case&both;rr=ref&both
            targets=maps['CORE6'].query("mapping_status=='mapped'").gene_symbol.tolist()
            vals=np.vstack([S.STRICT_848,G.loc[targets].values])
            df,diagnostic=adj(vals,cc,rr,True);diagnostic.update(contrast=contrast,model='shared_slide_sex_slide',n_case=int(cc.sum()),n_ref=int(rr.sum()),shared_slides=sorted(common));design_rows.append(diagnostic)
            if df is not None:
                df['name']=['STRICT_848']+targets;df['contrast']=contrast;df['model']='shared_slide_sex_slide'
                df['FDR_core6']=np.nan;df.loc[df.name!='STRICT_848','FDR_core6']=bh(df.loc[df.name!='STRICT_848','p'],6);adjust_rows.append(df)
mod=pd.concat(module_rows,ignore_index=True);mod['FDR_lesion_module']=np.nan
mask=~mod.contrast.str.startswith('IgAN_');mod.loc[mask,'FDR_lesion_module']=bh(mod.loc[mask,'p'],3)
mod.to_csv(O/'module_results.csv',index=False)
pd.concat(detection_rows,ignore_index=True).to_csv(O/'module_detection_sensitivity.csv',index=False)
genes=pd.concat(gene_rows,ignore_index=True)
lesion=~genes.contrast.str.startswith('IgAN_');genes['FDR_lesion_core18']=np.nan
genes.loc[lesion,'FDR_lesion_core18']=bh(genes.loc[lesion,'p'],18)
genes.to_csv(O/'all_frozen_gene_results.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(design_rows).to_csv(O/'model_identifiability_audit.csv',index=False)
adjusted=pd.concat(adjust_rows,ignore_index=True);adjusted.to_csv(O/'covariate_sensitivity.csv',index=False)
# Per sample PCA on all eligible normalized probes, centered (not standardized) as descriptive.
Y=X.loc[ok].T.to_numpy();Y-=Y.mean(axis=0);u,sv,v=np.linalg.svd(Y,full_matrices=False)
pca=pd.DataFrame({'PC1':u[:,0]*sv[0],'PC2':u[:,1]*sv[1],'group':md.group,'histology':md.histology,'slide':md.slide},index=md.index)
pca.to_csv(O/'PCA_coordinates.csv');variance=sv**2/(sv**2).sum()
fig,ax=plt.subplots(figsize=(7,5))
colors={'IgAN':'#12678C','KLD':'#DB7C26','GN':'#7B6399'}
for group in ['IgAN','GN','KLD']:
    q=pca[pca.group==group];ax.scatter(q.PC1,q.PC2,label=f'{group} (n={len(q)})',alpha=.85,s=25,color=colors[group])
ax.set_xlabel(f'PC1 ({variance[0]*100:.1f}%)');ax.set_ylabel(f'PC2 ({variance[1]*100:.1f}%)');ax.set_title('GSE116626: normalized probe-level PCA');ax.legend(frameon=False);fig.tight_layout();fig.savefig(O/'PCA_QC.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,5));rng=np.random.default_rng(SEED)
for j,group in enumerate(['KLD','GN','IgAN']):
    y=S.loc[md.group==group,'STRICT_848'];ax.scatter(j+rng.uniform(-.09,.09,len(y)),y,s=23,alpha=.75,color=colors[group]);ax.hlines(y.mean(),j-.20,j+.20,color='#17212B',linewidth=2)
ax.set_xticks(range(3),['KLD (7)','Other GN (22)','IgAN (52)']);ax.set_ylabel('Frozen 848 signed module score');ax.set_title('Whole-cortex external cohort • unadjusted');ax.text(0,-.19,'KLD on separate technical slides; not a clean disease effect',transform=ax.transAxes,fontsize=9);fig.tight_layout();fig.savefig(O/'module_score.png',dpi=180,bbox_inches='tight');plt.close(fig)
# Forest plot: exact 6 targets, primary descriptive and secondary shared-slide adjusted.
pr=genes[(genes.contrast=='IgAN_vs_KLD')&(genes.set=='CORE6')].sort_values('gene_symbol')
gn=adjusted[(adjusted.contrast=='IgAN_vs_GN')&(adjusted.model=='shared_slide_sex_slide')&(adjusted.name!='STRICT_848')].set_index('name').reindex(pr.gene_symbol)
fig,ax=plt.subplots(figsize=(8,4.9));yp=np.arange(len(pr))
ax.axvline(0,color='#777777',linewidth=1);ax.errorbar(pr.effect,yp-.13,xerr=[pr.effect-pr.CI_low,pr.CI_high-pr.effect],fmt='o',color='#D07A25',label='IgAN vs KLD: slide-confounded')
ax.errorbar(gn.effect,yp+.13,xerr=[gn.effect-gn.CI_low,gn.CI_high-gn.effect],fmt='s',color='#12678C',label='IgAN vs GN: shared slides + sex')
ax.set_yticks(yp,pr.gene_symbol);ax.invert_yaxis();ax.set_xlabel('Difference in normalized expression (95% CI)');ax.set_title('Six frozen candidates in GSE116626');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.18),ncol=1,fontsize=8,frameon=False);fig.tight_layout();fig.savefig(O/'core6_forest.png',dpi=180,bbox_inches='tight');plt.close(fig)
summary={'samples':md.group.value_counts().to_dict(),'histology':md.histology.value_counts().to_dict(),'slides':int(md.slide.nunique()),'KLD_slides':sorted(md.loc[md.group=='KLD','slide'].unique()),'shared_IgAN_KLD_slides':0,'shared_IgAN_GN_slides':sorted(set(md.loc[md.group=='IgAN','slide'])&set(md.loc[md.group=='GN','slide'])),'probe_count':len(X),'eligible_probe_count':int(ok.sum()),'detected_probe_count':int(dok.sum()),'gene_count':len(G),'detection_gene_count':len(D),'mapping':coverage,'PCA_explained_fraction':variance[:2].tolist(),'normalized_missing':int(X.isna().sum().sum()),'gene_summaries':{}}
for c in ['IgAN_vs_KLD','IgAN_vs_GN']:
 for k in ['CORE6','STRICT_848']:
    v=genes[(genes.contrast==c)&(genes.set==k)]
    summary['gene_summaries'][c+'_'+k]={'classification':v.classification.value_counts().to_dict(),'same_direction':int((v.direction_match==True).sum()),'opposite_direction':int((v.direction_match==False).sum())}
(O/'analysis_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
print('\nMODULE RESULTS\n',mod[['contrast','set','effect','CI_low','CI_high','p']].to_string(index=False))
print('\nCORE RESULTS\n',genes[(genes.set=='CORE6')&genes.contrast.str.startswith('IgAN_')][['contrast','gene_symbol','effect','CI_low','CI_high','p','FDR_planned_family','classification']].to_string(index=False))
print('\nADJUSTED\n',adjusted[['contrast','model','name','effect','CI_low','CI_high','p','FDR_core6']].to_string(index=False))
