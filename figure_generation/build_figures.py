from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from shutil import copy2
P=Path(__file__).resolve().parent; R=P.parent
A=R/'discovery_audit'; B=R/'external_cohort_analysis'/'outputs'; C=R/'evidence_scoring'/'outputs'; F=P/'figures'
F.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
blue='#21678c'; orange='#b06036'; grey='#66737c'; teal='#34856e'; purple='#78669c'
def save(fig,n):
 for ext in ['png','pdf']:fig.savefig(F/f'{n}.{ext}',dpi=250,bbox_inches='tight',facecolor='white')
 plt.close(fig)
def read(x):return pd.read_csv(x)
for src,dst in [('Figure2_formal_bulk_progression','Figure2_bulk_compartments'),('Figure4_evidence_components','Figure4_integrated_prioritization'),('Figure5_rank_stability','Figure5_rank_stability'),('FigureS6_weight_sensitivity','FigureS6_weight_sensitivity')]:
 for ext in ['png','pdf']:copy2(C/f'{src}.{ext}',F/f'{dst}.{ext}')
# Workflow
fig,ax=plt.subplots(figsize=(11,6));ax.axis('off');ax.set_xlim(0,11);ax.set_ylim(0,6)
def box(x,y,w,h,title,body,col):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.10,rounding_size=.12',fc='#f7f9fb',ec=col,lw=1.8))
 ax.text(x+.18,y+h-.26,title,va='top',ha='left',fontweight='bold',color=col,fontsize=11)
 ax.text(x+.18,y+h-.68,body,va='top',ha='left',fontsize=9.3,linespacing=1.25)
def arrow(x1,y1,x2,y2):ax.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle='-|>',color=grey,lw=1.5))
box(.15,4.0,3.2,1.5,'Renal discovery','Glomeruli: 14 / 10\nTubulointerstitium: 46 / 22\n848 strict genes; 43-case sensitivity',blue)
box(3.9,4.0,3.2,1.5,'Historical target selection','699-gene set; 26 candidates\nSix inherited; TNFRSF25 contextual\nPanel predates amended signature',blue)
box(7.65,4.0,3.2,1.5,'Cell and severity context','GSE127136 donor pseudobulk\nGSE286911: 3 + 3 pooled libraries\nProgression: 8 / 9, no joint FDR',teal)
arrow(7.12,4.75,7.62,4.75)
box(.15,1.85,3.2,1.5,'External renal expression','GSE116626: 52 / 7 / 22\nHealthy comparison confounded\nGSE93798: 20 / 22, supplemental',teal)
box(3.9,1.85,3.2,1.5,'Descriptive synthesis','Five evidence groups; maximum 7\nITGAX 4.67; CFH 4.50\nWeight and rule sensitivity',purple)
box(7.65,1.85,3.2,1.5,'Genetics context','Published IgAN genetics / QTL\nHematuria proxy: ancillary only\nNo IgAN-specific de novo coloc',orange)
arrow(1.75,3.98,1.75,3.37);arrow(3.37,2.60,3.87,2.60);arrow(7.62,2.60,7.12,2.60);ax.annotate('',xy=(7.10,3.35),xytext=(8.25,3.98),arrowprops=dict(arrowstyle='-|>',color=grey,lw=1.5));arrow(5.5,3.98,5.5,3.38)
ax.text(5.5,.95,'Fixed-panel hypothesis prioritization, not causal or clinical validation',ha='center',fontweight='bold',fontsize=12)
ax.text(5.5,.47,'All cohorts evaluated separately; counts denote analytical samples, not confirmed unique participants.',ha='center',fontsize=9,color=grey)
save(fig,'Figure1_study_design')
# Severity, raw audit counts
sev=read(C/'GSE286911_target_context_summary.csv').set_index('candidate_gene')
genes=['ITGAX','CFH','LYN','TNFSF15','ETS1','CARD9','TNFRSF25']
s=sev.loc[genes]; y=np.arange(len(s))
fig,ax=plt.subplots(figsize=(9,4.8),layout='constrained')
ax.barh(y,s.both_effects_testable,color='#d8e5ec',label='Both methods testable')
ax.scatter(s.actual_nominal_both[s.actual_nominal_both>0],y[s.actual_nominal_both>0]-.15,marker='o',color=blue,s=44,label='Nominal both, same method direction')
ax.scatter(s.nominal_same_disease_direction[s.nominal_same_disease_direction>0],y[s.nominal_same_disease_direction>0]+.15,marker='D',facecolor='white',edgecolor=teal,s=44,label='Nominal both, disease-direction match')
ax.scatter(s.both_FDR05_opposite_disease_direction[s.both_FDR05_opposite_disease_direction>0],y[s.both_FDR05_opposite_disease_direction>0],marker='x',color=orange,s=55,label='Both genome-wide FDR, reversal')
ax.set(yticks=y,yticklabels=genes,xlim=(-.3,8.4),xticks=range(9),xlabel='Number of cell classes (out of 8)')
ax.invert_yaxis();ax.set_title('Severity context: six pooled libraries (3 + 3); markers only for positive counts',loc='left',fontweight='bold')
ax.legend(loc='upper center',bbox_to_anchor=(.48,-.15),ncol=2,frameon=False,fontsize=8.4);save(fig,'Figure3_severity_context_analysis')
# External cohorts: modules separately from gene adjusted sensitivity
mb=read(B/'module_results.csv').query("set=='STRICT_848'").set_index('contrast'); ma=read(B/'GSE93798/module_results.csv').query("set=='STRICT_848'").iloc[0]
adj=read(B/'covariate_sensitivity.csv'); aa=read(B/'GSE93798/adjusted_sensitivity.csv')
mg=adj.query("name=='STRICT_848' and model=='shared_slide_sex_slide'").iloc[0]; ms=aa.query("name=='STRICT_848' and model=='shared_title_stratum'").iloc[0]
fig,(ax,ax2)=plt.subplots(1,2,figsize=(12.5,6),gridspec_kw={'width_ratios':[1.1,1]},layout='constrained')
rows=[mb.loc['IgAN_vs_KLD'],mb.loc['IgAN_vs_GN'],mg,ma,ms]
labels=['GSE116626 vs KLD (confounded)','GSE116626 vs GN (full)','GSE116626 vs GN (adjusted)','GSE93798 vs control (full)','GSE93798 vs control (adjusted)']
for j,(z,label) in enumerate(zip(rows,labels)):
 col=orange if j==0 else (teal if j>=3 else grey)
 ax.errorbar(z.effect,j,xerr=[[z.effect-z.CI_low],[z.CI_high-z.effect]],fmt='o',color=col,capsize=3)
 ax.text(.98,j-.24,f'P = {z.p:.3g}',ha='right',transform=ax.get_yaxis_transform(),fontsize=8.6,color=col)
ax.set(yticks=range(5),yticklabels=labels,xlabel='Signed module difference (95% CI)',ylim=(4.5,-.55),xlim=(-.13,.78));ax.axvline(0,color=grey,lw=.8,ls='--');ax.set_title('A  Frozen 848-gene module',loc='left',fontweight='bold')
core=read(B/'GSE93798/CORE6_results.csv').set_index('gene_symbol')
a2=aa.query("model=='shared_title_stratum'").set_index('name')
for j,g in enumerate(genes[:6]):
 for z,dy,col in [(core.loc[g],-.13,blue),(a2.loc[g],.13,teal)]:
  ax2.errorbar(z.effect,j+dy,xerr=[[z.effect-z.CI_low],[z.CI_high-z.effect]],fmt='o',color=col,capsize=2)
 q=a2.loc[g,'FDR_core6'];ax2.text(.99,j,f'q={q:.3g}',ha='right',va='center',fontsize=8,transform=ax2.get_yaxis_transform())
ax2.set(yticks=range(6),yticklabels=genes[:6],xlabel='GSE93798 log₂ expression difference (95% CI)',ylim=(5.55,-.55),xlim=(-.65,1.95))
ax2.axvline(0,color=grey,lw=.8,ls='--');ax2.set_title('B  Supplemental gene-level contrasts',loc='left',fontweight='bold')
ax2.scatter([],[],c=blue,label='All deposited');ax2.scatter([],[],c=teal,label='Shared title strata, adjusted');ax2.legend(frameon=False,loc='lower center',bbox_to_anchor=(.50,-.22),fontsize=8)
save(fig,'Figure6_external_expression')
# Historical vs primary sensitivity
old=read(A/'outputs/historical43_all_common_genes.csv.gz'); new=read(A/'outputs/revised46_all_common_genes.csv.gz')
merge=old.merge(new,on='gene_id',suffixes=('_43','_46'))
fig,axs=plt.subplots(1,2,figsize=(10,4.4),layout='constrained')
for ax,col,title in zip(axs,['log2FoldChange_shrunk_T','logFC_T'],['DESeq2','edgeR']):
 x,y=merge[col+'_43'],merge[col+'_46'];ax.scatter(x,y,s=3,alpha=.25,color=blue,rasterized=True)
 m=max(abs(x).max(),abs(y).max());ax.plot([-m,m],[-m,m],color=grey,lw=.8,ls='--')
 ax.set(xlabel='Historical 43-case log₂ FC',ylabel='Full 46-case log₂ FC',title=title)
save(fig,'FigureS1_bulk_effect_concordance')
fig,ax=plt.subplots(figsize=(8.6,4.5),layout='constrained')
labels=['DESeq2 cross-compartment','edgeR cross-compartment','Strict four-test','Strict within historical 699']
x=np.arange(4)
for a,offset,col,label in [([882,813,711,417],-.18,grey,'Historical 43'),([1023,944,848,486],.18,blue,'Primary 46')]:
 bars=ax.bar(x+offset,a,.34,color=col,label=label);ax.bar_label(bars,fontsize=9,padding=3)
ax.set(xticks=x,xticklabels=labels,ylabel='Number of genes',ylim=(0,1180));ax.tick_params(axis='x',rotation=12);ax.legend(frameon=False);save(fig,'FigureS2_cross_compartment_robustness')
# selected gene 4 methods, exact values
g=new.set_index('gene_symbol'); cols=['log2FoldChange_shrunk_G','logFC_G','log2FoldChange_shrunk_T','logFC_T']; qcols=['padj_G','FDR_G','padj_T','FDR_T']
fig,ax=plt.subplots(figsize=(8,4.8),layout='constrained');x=np.arange(6)
for j,(c,q,col) in enumerate(zip(cols,qcols,[blue,'#6ba4bf',orange,'#e0ab75'])):
 vals=g.loc[genes[:6],c]; qs=g.loc[genes[:6],q]; xx=x+(j-1.5)*.17
 ax.bar(xx,vals,.16,label=['Glom DESeq2','Glom edgeR','TI DESeq2','TI edgeR'][j],color=col)
 for i,ok in enumerate(qs<.05):
  if ok:ax.text(xx[i],vals.iloc[i]+.04,'*',ha='center',fontsize=9)
ax.set(xticks=x,xticklabels=genes[:6],ylabel='log₂ fold change');ax.set_ylim(0,2.08);ax.legend(ncol=2,frameon=False,loc='upper right');ax.text(.01,.98,'* FDR < 0.05',transform=ax.transAxes,va='top');save(fig,'FigureS3_key_gene_cross_method_agreement')
fig,ax=plt.subplots(figsize=(6.5,3.8),layout='constrained');bars=ax.bar(['Myeloid','Proximal tubule','T/NK'],[45,173,28],color=teal);ax.bar_label(bars,padding=3);ax.set(ylabel='Genes with both-method FDR < 0.05\nand concordant direction',ylim=(0,200));save(fig,'FigureS4_pseudobulk_cross_method_robustness')
d=read(A/'inputs/hematuria_proxy_coloc_prior_sensitivity.csv')
fig,ax=plt.subplots(figsize=(7.5,4.6),layout='constrained')
for g in genes[:6]:
 z=d[d.gene_symbol.eq(g)].sort_values('p12');ax.plot(z.p12,z.PP_H4,'o-',label=g,lw=1.5)
ax.axhline(.5,color=grey,ls='--',lw=1,label='Moderate threshold');ax.axhline(.8,color=grey,ls=':',lw=1,label='Strong (additional rule applies)')
ax.set(xscale='log',ylim=(0,.85),xlabel='Prior p12',ylabel='PP.H4',title='Exploratory hematuria-related proxy (not IgAN-specific)');ax.legend(ncol=2,frameon=False,fontsize=8);save(fig,'FigureS5_coloc_prior_sensitivity')
