"""Compare crossing definitions across tissue pairs and illustrate the replicated Aplp2 comparison."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
pairs=pd.read_table(root/'trajectory_panel_crossing_pairs.tsv')
means=pd.read_table(root/'trajectory_panel_crossing_means.tsv')
fig,axes=plt.subplots(3,2,figsize=(7.1,7.65),layout='constrained')
selected=pairs[(pairs.ENCODE_half.abs()>.25)&(pairs.ENCODE_common.abs()>.25)]
colors={True:'#a64c32',False:'#47778b'}
for ax,study,title,table in zip(axes[0],['ENCODE','external'],['(a) ENCODE discovery','(b) External follow-up'],[pairs,selected]):
    for _,v in table.iterrows():
        if not np.isfinite(v[study+'_common']) or not np.isfinite(v[study+'_half']):continue
        highlight=abs(v.ENCODE_half)>.25 and abs(v.ENCODE_common)>.25
        col=colors[v.ENCODE_half*v.ENCODE_common<0] if highlight else '.77'
        ax.scatter(v[study+'_half'],v[study+'_common'],s=9,color=col,alpha=.72,linewidths=0)
    ax.axhline(0,color='.45',lw=.6);ax.axvline(0,color='.45',lw=.6)
    ax.set(xlabel='Half-change timing difference (days)',ylabel='Common-level difference (days)')
    ax.set_title(title,loc='left',size=9,weight='bold')
for ax,study,title in zip(axes[1],['ENCODE','external'],['(c) Aplp2 in ENCODE','(d) Aplp2 in external RNA']):
    r=pairs.query("gene=='Aplp2' and tissue1=='forebrain' and tissue2=='midbrain'").iloc[0]
    ax.axhline(r.target,color='.45',ls=':',label='Common level',lw=.8)
    for t,col in [('forebrain','#167477'),('midbrain','#a65437')]:
        v=means[(means.tissue==t)&(means.event==r.event)&(means.study==study)].sort_values('stage')
        x=v.stage.str[1:].astype(float).to_numpy();y=v['mean'].to_numpy()
        ax.plot(x,y,'o-',color=col,ms=3,lw=1.2,label=t.capitalize())
        for level,marker in [((y[0]+y[-1])/2,'D'),(r.target,'s')]:
            i=np.flatnonzero((y[:-1]<level)&(y[1:]>=level))[0]
            day=x[i]+(level-y[i])/(y[i+1]-y[i]);ax.plot(day,level,marker,mfc='white',mec=col,ms=5)
    ax.set(xticks=x,xlabel='Embryonic day',ylabel='Exon inclusion (%)',ylim=(0,100))
    ax.set_title(title,loc='left',size=9,weight='bold')
axes[1,0].legend(frameon=False,fontsize=6)
curves=pd.read_table(root/'trajectory_panel_cpg_curves.tsv').query("gene=='Aplp2' and tissue1=='forebrain' and tissue2=='midbrain' and study=='external'")
for ax,t,letter in zip(axes[2],['forebrain','midbrain'],'ef'):
    for feature,col,style,label in [('local','#187476','-','Local CpG'),('control','#ac623e','--','Distant CpG'),('shared_local','#76628d',':','Shared local change')]:
        v=curves[(curves.tissue==t)&(curves.feature==feature)].sort_values('stage')
        x=v.stage.str[1:].astype(float)
        ax.plot(x,v.predicted,style,color=col,label=label,lw=1.2)
    ax.plot(x,v.observed,'o-',color='#292b30',ms=2.5,lw=1,label='External RNA')
    ax.axhline(r.target,color='.6',ls=':',lw=.7)
    ax.set(xticks=x,xlabel='Embryonic day',ylabel='Exon inclusion (%)',ylim=(0,100))
    ax.set_title(f'({letter}) Aplp2 forecast in {t}',loc='left',size=9,weight='bold')
axes[2,0].legend(frameon=False,fontsize=5.8,ncol=2,loc='upper left')
for ax in axes.flat:
    ax.spines[['right','top']].set_visible(False)
    ax.tick_params(labelsize=7);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_panel_crossing_figure.{ext}',bbox_inches='tight',pad_inches=.08)
