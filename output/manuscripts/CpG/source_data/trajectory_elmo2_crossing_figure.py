"""Show absolute exon levels alongside timing relative to each tissue's excursion."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

root=Path(__file__).resolve().parent
data=pd.read_table(root/'trajectory_elmo2_window_specimens.tsv')
scores=pd.read_table(root/'trajectory_elmo2_crossing_scores.tsv')
fig,axes=plt.subplots(2,2,figsize=(7.1,5.25),layout='constrained')
colors={'forebrain':'#187476','midbrain':'#aa5938'}
ages=np.arange(10.5,17)
for ax,feature,title in zip(axes.flat[:3],['ENCODE','external','B'],['(a) ENCODE exon inclusion','(b) External exon inclusion','(c) CpG B methylation']):
    for t,col in colors.items():
        d=data[(data.feature==feature)&(data.tissue==t)&(data.stage!='P0')].copy()
        d['day']=d.stage.str[1:].astype(float)
        ax.scatter(d.day,d.value,s=8,color=col,alpha=.32,linewidths=0)
        ax.plot(ages,d.groupby('day').value.mean().reindex(ages),color=col,label=t.capitalize(),lw=1.2)
        for rule,cut,marker in [('absolute',40,'o'),('to_extreme',.5,'D')]:
            day=scores[(scores.feature==feature)&(scores.rule==rule)&(scores.threshold==cut)][t].iloc[0]
            vals=d.groupby('day').value.mean().reindex(ages)
            ax.plot(day,np.interp(day,ages,vals),marker=marker,ms=5,mfc='white',mec=col)
    ax.axhline(40,ls=':',lw=.8,color='.5',zorder=0)
    ax.set(xticks=ages,xlabel='Embryonic day',ylabel='Protected calls (%)' if feature=='B' else 'Exon inclusion (%)',ylim=(0,100))
    ax.set_title(title,loc='left',size=9,weight='bold')
axes[0,0].legend(frameon=False,fontsize=7)
axes[0,1].legend(handles=[Line2D([],[],marker=m,ls='',mfc='white',mec='.2',label=l) for m,l in [('o','40% level'),('D','Half of own excursion')]],frameon=False,fontsize=6,loc='lower right')
ax=axes[1,1]
for j,(feature,label) in enumerate([('ENCODE','ENCODE RNA'),('external','External RNA'),('B','CpG B'),('AB','CpG pair')]):
    for off,m,rule,cut in [(-.12,'o','absolute',40),(.12,'D','to_extreme',.5)]:
        row=scores[(scores.feature==feature)&(scores.rule==rule)&(scores.threshold==cut)].iloc[0]
        ax.plot([row.min_gap,row.max_gap],[j+off]*2,color='.65',lw=1)
        ax.plot(row.mid_minus_fore,j+off,m,color='#374e68',ms=4)
bam=pd.read_table(root/'trajectory_elmo2_bam_crossings.tsv').query('threshold==40').set_index('rule')
gap=bam.midbrain-bam.forebrain
ax.plot([gap.min(),gap.max()],[4,4],lw=3,color='#187476')
ax.plot(gap['strict'],4,'o',mfc='white',mec='#187476',ms=4)
ax.axvline(0,lw=.8,ls=':',color='.4')
ax.set(yticks=range(5),yticklabels=['ENCODE RNA','External RNA','CpG B','CpG pair','CpG B, read filters'],xlabel='Midbrain minus forebrain crossing day',ylim=(4.6,-.6))
ax.set_title('(d) Difference between tissues',loc='left',size=9,weight='bold')
for ax in axes.flat:
    ax.tick_params(labelsize=7)
    ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    ax.spines[['top','right']].set_visible(False)
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_elmo2_crossing_figure.{ext}',bbox_inches='tight',pad_inches=.08)
