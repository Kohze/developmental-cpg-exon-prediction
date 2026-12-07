from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
s=pd.read_table(root/'trajectory_all_tissue_difference_scores.tsv')
fig,((a,b),(c,d))=plt.subplots(2,2,figsize=(7.1,6),layout='constrained')
v=s[(s.subset=='all')&(s.comparator=='zero_error')].sort_values('pair')
y=np.arange(len(v))
a.hlines(y,v.lower,v.upper,color='#206e74',lw=1)
a.scatter(v.difference,y,color='#206e74',s=18)
a.set_yticks(y,[f'{p} ({n})' for p,n in zip(v.pair,v.genes)],fontsize=7)
a.axvline(0,color='.45',lw=.8,ls=':')
a.invert_yaxis()
a.set_xlabel('Local minus equal-change error (pp)',fontsize=8)
labels=['equal changes','local CpG','distant CpG','ENCODE RNA','RNA and local CpG','RNA and distant CpG']
for subset,off,col,label in [('all',-.14,'#206e74','All'),('strong',.14,'#a45232','ENCODE difference >=10 pp')]:
    scores=pd.read_table(root/f'trajectory_all_tissue_difference_crossfit_{subset}.tsv')[labels].mean()
    b.scatter(scores,np.arange(len(labels))+off,s=20,color=col,label=label)
b.set(yticks=np.arange(len(labels)),yticklabels=labels,ylim=(6.1,-.65),xlabel='External absolute error (pp)')
b.legend(loc='lower left',frameon=False,fontsize=6)
for ax,t in [(a,'a   Frozen local predictions'),(b,'b   Held-out genes')]:
    ax.set_title(t,loc='left',size=10,weight='bold')
    ax.tick_params(labelsize=7)
    ax.spines[['top','right']].set_visible(False)
held=pd.read_table(root/'trajectory_tissue_transfer_errors.tsv')
held=held[held.pair.ne('all')].sort_values('pair')
for col,marker,color,label,off in [('RNA','o','#206e74','RNA',-.12),('RNA plus local','x','#a45232','RNA + local',0),('ENCODE only','s','#666666','ENCODE only',.12)]:
    c.scatter(held[col]-held.equal,np.arange(len(held))+off,marker=marker,color=color,s=16,label=label)
c.set_yticks(range(len(held)),held.pair,fontsize=7)
c.set_ylim(len(held)+.25,-.6)
c.axvline(0,color='.45',lw=.8,ls=':')
c.set_xlabel('Error minus equal-change error (pp)',fontsize=8)
c.legend(frameon=False,ncol=3,fontsize=6,loc='lower center')
trio=pd.read_table(root/'trajectory_tissue_transfer_trio_intervals.tsv',index_col=0)
matched=pd.read_table(root/'trajectory_tissue_transfer_matched_amplitude.tsv').set_index('tolerance').loc[2]
trio.loc['matched magnitude']=[matched.difference,matched.lower,matched.upper]
d.hlines(range(len(trio)),trio.lower,trio.upper,color='#206e74',lw=1)
d.scatter(trio.effect,range(len(trio)),s=20,color='#206e74')
d.set_yticks(range(4),['Brain / brain','Liver / brain','Paired difference','Magnitude matched'],fontsize=7)
d.set_ylim(3.6,-.6)
d.axvline(0,color='.45',lw=.8,ls=':')
d.set_xlabel('RNA minus equal-change error (pp)',fontsize=8)
for ax,t in [(c,'c   Held-out tissues'),(d,'d   Matched tissue trios')]:
    ax.set_title(t,loc='left',size=10,weight='bold')
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=7)
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_all_tissue_difference_figure.{ext}')
