"""Display tissue-specific prediction errors and observed contrasts on ENCODE-selected dates."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
s=pd.read_table(root/'trajectory_paired_brain_contrasts.tsv')
p=pd.read_table(root/'trajectory_paired_brain_peak_intervals.tsv').sort_values('observed_encode')
fig=plt.figure(figsize=(7.1,5.75),layout='constrained')
grid=fig.add_gridspec(2,2,height_ratios=[1,1.3])
for j,(comp,title) in enumerate([('distant','a   Relative to distant CpGs'),('zero','b   Relative to zero change')]):
    ax=fig.add_subplot(grid[0,j])
    for series,color,off,marker in [('ENCODE','#206f72',-.1,'o'),('GSE100685','#a5522c',.1,'s')]:
        v=s[(s.series==series)&(s.step=='all')&(s.comparator==comp)].set_index('tissue').loc[['hindbrain','midbrain','midbrain minus hindbrain']]
        y=np.arange(3)+off
        ax.hlines(y,v.lower,v.upper,color=color,lw=1)
        ax.scatter(v.difference,y,color=color,s=16,marker=marker,label=series)
    ax.set(yticks=range(3),yticklabels=['Hindbrain','Midbrain','Tissue difference'],ylim=(2.65,-.5),xlim=(-5.2,6.5),xlabel='Excess absolute error (pp)')
    ax.axvline(0,color='.55',lw=.8,ls=':')
    ax.set_title(title,loc='left',size=10,weight='bold')
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=8)
    if j==0:ax.legend(frameon=False,fontsize=7,loc='lower left',ncol=2)
ax=fig.add_subplot(grid[1,:])
x=np.arange(len(p))
ax.vlines(x,p.observed_encode,p.observed_external,color='.7',lw=.8)
for col,color,marker,label in [('observed_encode','#206f72','o','ENCODE RNA'),('observed_external','#a5522c','s','External RNA'),('local_pred','#444444','x','Local CpG')]:
    ax.scatter(x,p[col],color=color,s=18,marker=marker,label=label,zorder=3)
ax.axhline(0,color='.55',ls=':',lw=.8)
ax.set_xticks(x,p.gene,rotation=55,ha='right',fontsize=7.5)
ax.set(ylabel='Midbrain minus hindbrain\nchange in exon inclusion (pp)')
ax.spines[['top','right']].set_visible(False)
ax.set_title('c   Largest tissue difference per exon selected in ENCODE',loc='left',size=10,weight='bold')
ax.legend(frameon=False,ncol=3,fontsize=7)
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_paired_brain_figure.{ext}')
