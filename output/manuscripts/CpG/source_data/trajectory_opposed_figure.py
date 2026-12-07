"""Display Tecr RNA trajectories and the two frozen single-site predictions."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
paths=pd.read_table(root/'trajectory_opposed_paths.tsv')
paths=paths[(paths.gene=='Tecr')&(paths['first']==1)&(paths['last']==3)]
event,=paths.event.unique()
c=pd.read_table(root/'trajectory_opposed_locus_counts.tsv.gz')
c=c[(c.event==event)&(c[['left_total','right_total']].min(axis=1)>=20)].copy()
c['usage']=50*(c.left_inc/c.left_total+c.right_inc/c.right_total)
stages=[f'E{x}.5' for x in range(10,17)]+['P0']
fig,axes=plt.subplots(3,2,figsize=(7.1,6.6),layout='constrained')
tissues=['forebrain','hindbrain','liver']
colors=['#147678','#626091','#aa512e']
for i,study in enumerate(['ENCODE','external']):
    ax=axes[0,i]
    for tissue,col in zip(tissues,colors):
        v=c[(c.study==study)&(c.tissue==tissue)].copy()
        v['time']=v.stage.map({s:j for j,s in enumerate(stages)});v=v.dropna(subset=['time'])
        ax.scatter(v.time,v.usage,s=7,alpha=.35,color=col,lw=0)
        g=v.groupby('time').usage.agg(['mean','count']).reindex(range(8))
        ax.plot(g.index,g['mean'].where(g['count']==2),marker='o',ms=2.8,lw=1,color=col,label=tissue.capitalize())
    ax.axvspan(1,3,color='#e8dfc4',alpha=.4,zorder=0)
    ax.set(xticks=range(8),xticklabels=stages,ylabel='Exon inclusion (%)',ylim=(0,103))
    ax.set_title(f'({"ab"[i]}) Tecr '+('in ENCODE RNA' if i==0 else 'in external RNA'),loc='left',size=9)
    ax.tick_params(axis='x',rotation=35)
    if i==0:ax.legend(frameon=False,fontsize=6,ncol=3,loc='lower center',columnspacing=.7,handlelength=1.1)
for j,(fid,loc) in enumerate([(1253,'downstream'),(1254,'upstream')]):
    ax=axes[1,j]
    for i,tissue in enumerate(tissues):
        for side in ['a','b']:
            u=paths[(paths.fid==fid)&(paths['tissue_'+side]==tissue)]
            if len(u):break
        row=u.iloc[0]
        for offset,k,col,marker,label in [(-.15,'observed_x','#343941','o','External RNA'),(0,'local_pred_e','#147678','s','Local CpG'),(.15,'control_pred_e','#aa512e','^','Distant CpG')]:
            ax.plot(i+offset,row[k+'_'+side],marker,color=col,ms=5,label=label if i==0 else None)
    ax.axhline(0,color='.55',lw=.8)
    ax.set(xticks=range(3),xticklabels=[s.capitalize() for s in tissues],xlim=(-.5,2.5),ylim=(-43,19),ylabel='E11.5 to E13.5 change (pp)')
    ax.set_title(f'({"cd"[j]}) Forecast from {loc} CpG',loc='left',size=9)
    if j==0:ax.legend(frameon=False,fontsize=6,loc='lower center',ncol=3,columnspacing=.7,handlelength=1)
dna=pd.read_table(root/'daily_frozen_cpg_specimens.tsv.gz' if (root/'daily_frozen_cpg_specimens.tsv.gz').exists() else root.parent/'all_switches_dec01/daily_frozen_cpg_specimens.tsv.gz')
dna['stage']='E'+dna.age.astype(str)
later=pd.read_table(root/'later_methylation.tsv.gz')
later['stage']=later.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
dna=pd.concat([dna,later])
for j,(fid,loc) in enumerate([(1253,'downstream'),(1254,'upstream')]):
    ax=axes[2,j]
    for tissue,col in zip(tissues,colors):
        v=dna[(dna.fid==fid)&(dna.tissue==tissue)&dna.stage.isin(stages)].copy()
        assert not v.biosample.duplicated().any()
        v['time']=v.stage.map(stages.index)
        v['pct']=v['mean'] if fid==1253 else 100-v['mean']
        ax.scatter(v.time,v.pct,s=7,alpha=.35,color=col,lw=0)
        gs=v.groupby('time').pct.agg(['mean','count']).reindex(range(8))
        ax.plot(gs.index,gs['mean'].where(gs['count']==2),marker='o',ms=2.8,lw=1,color=col)
    ax.axvspan(1,3,color='#e8dfc4',alpha=.4,zorder=0)
    ax.set(xticks=range(8),xticklabels=stages,ylabel='Protected calls (%)',ylim=(0,103))
    ax.set_title(f'({"ef"[j]}) Measured {loc} CpG',loc='left',size=9)
    ax.tick_params(axis='x',rotation=35)
for ax in axes.flat:
    ax.spines[['right','top']].set_visible(False);ax.tick_params(labelsize=7);ax.yaxis.label.set_size(8)
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_opposed_figure.{ext}',bbox_inches='tight')
