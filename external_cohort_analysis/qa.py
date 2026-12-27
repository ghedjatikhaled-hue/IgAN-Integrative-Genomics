"""Independent numerical and consistency checks of external cohort analysis outputs."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
import json,hashlib,gzip
P=Path(__file__).resolve().parent;I=P/'inputs';O=P/'outputs'
q=[]
def check(name,condition):
 assert condition,name
 q.append(name)
# Frozen source is unchanged across discovery and external cohort analyses via recorded preanalysis digests.
f=pd.read_csv(I/'frozen_848_signed_Ensembl.csv')
check('848 unique Ensembl IDs, 454 up, 394 down',len(f)==848 and f.gene_id.is_unique and f.direction.value_counts().to_dict()=={'up':454,'down':394})
for expected,file in [('38d7a2839a5ef3d75107bd0ef193664e8cafba01c747a92e3b6f5fd134cc021e','frozen_848_signed_Ensembl.csv'),('d22744a742c625eeff3bf8167543108b9c90c367b882ff5901b500ae40f75268','target_selection_and_bulk_audit.csv')]:
 check('frozen '+file,hashlib.sha256((I/file).read_bytes()).hexdigest()==expected)
md=pd.read_csv(O/'sample_metadata.csv',index_col=0)
check('GSE116626 81 unique sample IDs',len(md)==81 and md.index.is_unique)
check('GSE116626 group counts',md.group.value_counts().to_dict()=={'IgAN':52,'GN':22,'KLD':7})
check('KLD has no shared slide',not(set(md[md.group=='KLD'].slide)&set(md[md.group!='KLD'].slide)))
S=pd.read_csv(O/'signed_module_sample_scores.csv',index_col=0)
G=pd.read_csv(O/'gene_normalized_median_expression.csv.gz',index_col=0)
for g in ['KLD','GN']:
 result=pd.read_csv(O/f'CORE6_IgAN_vs_{g}.csv')
 for _,r in result.iterrows():
  a=G.loc[r.gene_symbol,md.index[md.group=='IgAN']];b=G.loc[r.gene_symbol,md.index[md.group==g]]
  tt=stats.ttest_ind(a,b,equal_var=False)
  check(f'{g} Welch {r.gene_symbol}',np.isclose(tt.pvalue,r.p,rtol=1e-10) and np.isclose(a.mean()-b.mean(),r.effect))
 check(f'{g} BH6 SciPy',np.allclose(stats.false_discovery_control(result.p),result.FDR_planned_family,atol=1e-12))
 r=pd.read_csv(O/f'STRICT_848_IgAN_vs_{g}.csv')
 check(f'{g} all frozen IDs and BH848',len(r)==848 and set(r.gene_id)==set(f.gene_id) and np.allclose(stats.false_discovery_control(r.p.fillna(1))[r.p.notna()],r.FDR_planned_family[r.p.notna()],atol=1e-12))
 result=pd.read_csv(O/'module_results.csv').query("contrast==@('IgAN_vs_'+g)") if False else pd.read_csv(O/'module_results.csv')
 z=result[(result.contrast=='IgAN_vs_'+g)&(result.set=='STRICT_848')].iloc[0]
 tt=stats.ttest_ind(S.loc[S.group=='IgAN','STRICT_848'],S.loc[S.group==g,'STRICT_848'],equal_var=False)
 check(f'{g} Welch module',np.isclose(tt.pvalue,z.p,rtol=1e-10))
p=O/'GSE93798';m=pd.read_csv(p/'sample_metadata.csv',index_col=0);s=pd.read_csv(p/'signed_module_scores.csv',index_col=0)
check('GSE93798 group counts',m.group.value_counts().to_dict()=={'Control':22,'IgAN':20} and m.index.is_unique)
check('distinct accessions between validation series',not(set(md.index)&set(m.index)))
r=pd.read_csv(p/'CORE6_results.csv')
check('GSE93798 core BH6 SciPy',np.allclose(stats.false_discovery_control(r.p),r.FDR_planned_family))
r=pd.read_csv(p/'STRICT_848_results.csv')
check('GSE93798 all frozen IDs and BH848',len(r)==848 and set(r.gene_id)==set(f.gene_id) and np.allclose(stats.false_discovery_control(r.p.fillna(1))[r.p.notna()],r.FDR_planned_family[r.p.notna()]))
z=pd.read_csv(p/'module_results.csv').query("set=='STRICT_848'").iloc[0]
tt=stats.ttest_ind(s.loc[s.group=='IgAN','STRICT_848'],s.loc[s.group=='Control','STRICT_848'],equal_var=False)
check('GSE93798 Welch module',np.isclose(z.p,tt.pvalue,rtol=1e-10))
loo=pd.read_csv(p/'leave_one_IgAN_out.csv')
check('all 20 case omissions, seven tests each',len(loo)==140 and loo.omitted_GSM.nunique()==20 and loo.groupby('omitted_GSM').size().eq(7).all())
check('all GSE93798 expected original gene counts',json.loads((p/'summary.json').read_text())['coverage']['STRICT_848']['mapped']==738)
check('all GSE116626 expected original mapped counts',json.loads((O/'analysis_summary.json').read_text())['mapping']['STRICT_848']['mapped']==683)
(O/'QA_CHECKS.txt').write_text('\n'.join('PASS: '+v for v in q)+'\n')
print(len(q),'checks passed')
