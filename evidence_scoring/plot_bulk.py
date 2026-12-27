from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BASE=Path(__file__).resolve().parent
I,O=BASE/'inputs',BASE/'outputs'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(2,2,figsize=(12,9),layout='constrained')
def volcano(ax,file,title,subtitle):
    d=pd.read_csv(I/file)
    d=d[d.padj.notna() & d.log2FoldChange_shrunk.notna()]
    h=d.padj.lt(.05)
    y=-np.log10(d.padj.clip(lower=np.finfo(float).tiny))
    ax.scatter(d.loc[~h,'log2FoldChange_shrunk'],y[~h],s=4,color='#a3aeb6',alpha=.35,rasterized=True,linewidths=0)
    for pos,col in [(True,'#ac533c'),(False,'#27678b')]:
        mask=h & ((d.log2FoldChange_shrunk>=0)==pos)
        ax.scatter(d.loc[mask,'log2FoldChange_shrunk'],y[mask],s=7,color=col,alpha=.7,rasterized=True,linewidths=0)
    ax.axhline(-np.log10(.05),ls='--',lw=.8,color='#444444')
    ax.axvline(0,lw=.6,color='#999999')
    ax.set(xlabel='Shrunken log₂ fold change',ylabel='−log₁₀(DESeq2 adjusted P)')
    ax.set_title(title+'\n'+subtitle+f' | {h.sum():,} FDR < 0.05',loc='left',fontsize=11)
    return int(h.sum())
counts={}
counts['glomerular']=volcano(axes[0,0],'GSE141295_IgAN_vs_Control_DESeq2_results.csv.gz','A  Glomerular disease contrast','14 IgAN / 10 controls')
counts['tubulointerstitial']=volcano(axes[0,1],'GSE175759_all46_IgAN_vs_Control_DESeq2_results.csv.gz','B  Tubulointerstitial disease contrast','46 IgAN / 22 controls')
d=pd.read_csv(I/'revised46_all_common_genes.csv.gz')
s=d.strict
assert len(d)==16676 and s.sum()==848
a=axes[1,0]
a.scatter(d.loc[~s,'log2FoldChange_shrunk_G'],d.loc[~s,'log2FoldChange_shrunk_T'],s=5,color='#a3aeb6',alpha=.25,rasterized=True,linewidths=0)
for direction,col in [('up','#ac533c'),('down','#27678b')]:
    mask=s & d.direction.eq(direction)
    a.scatter(d.loc[mask,'log2FoldChange_shrunk_G'],d.loc[mask,'log2FoldChange_shrunk_T'],s=10,color=col,alpha=.75,label=f'{direction.capitalize()}: {mask.sum()}',rasterized=True,linewidths=0)
a.axhline(0,lw=.7,color='#888');a.axvline(0,lw=.7,color='#888')
a.set(xlabel='Glomerular shrunken log₂ FC',ylabel='Tubulointerstitial shrunken log₂ FC')
a.set_title('C  Cross-compartment concordance\n848 strict: FDR < 0.05 in both methods and both compartments',loc='left',fontsize=10)
a.legend(frameon=False,loc='upper left')
counts['progression']=volcano(axes[1,1],'GSE210098_DESeq2_results.csv.gz','D  Progression contrast','8 progressors / 9 non-progressors')
assert counts['progression']==95
axes[1,1].text(.98,.97,'edgeR FDR < 0.05: 0\nStrict joint FDR: 0',transform=axes[1,1].transAxes,ha='right',va='top',bbox=dict(facecolor='white',edgecolor='#ccc',boxstyle='round,pad=.4'),fontsize=10)
fig.suptitle('Formal renal bulk expression results',fontsize=16,fontweight='bold')
for ext in ['pdf','png']:fig.savefig(O/f'Figure2_formal_bulk_progression.{ext}',dpi=200,bbox_inches='tight')
plt.close(fig)
pd.Series(counts,name='DESeq2_FDR05').to_csv(O/'Figure2_panel_FDR_counts.csv')
