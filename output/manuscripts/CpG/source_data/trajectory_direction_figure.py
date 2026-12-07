"""Class-balanced direction prediction in staged external mouse RNA."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
d=pd.read_table(root/'trajectory_direction_scores.tsv')
fig,axes=plt.subplots(1,3,figsize=(7.1,2.95),layout='constrained')
groups=[('all','All'),('ENCODE strong','Strong'),('strong unflagged','Strong, QC')]
sources=[('local','Local CpG','#147679','o'),('distant','Distant CpG','#a55031','s'),('rna','ENCODE RNA','#444750','^')]
a,b,c=axes
for j,(key,label,col,marker) in enumerate(sources):
    rows=d[d.measure==key].set_index('subset').loc[[g for g,_ in groups]]
    x=np.arange(3)+(j-1)*.18
    a.errorbar(x,100*rows.score,yerr=100*np.array([rows.score-rows.lo,rows.hi-rows.score]),fmt=marker,color=col,label=label,ms=3,lw=.9)
    row=rows.loc['ENCODE strong']
    b.plot([0,1],100*np.array([row.decrease_accuracy,row.increase_accuracy]),marker=marker,color=col,lw=1.1,ms=4)
a.set(xticks=range(3),xticklabels=[label for _,label in groups],ylabel='Balanced accuracy (%)',ylim=(35,100),title='(a) External RNA direction')
a.legend(frameon=False,fontsize=6,loc='upper left')
b.set(xticks=[0,1],xticklabels=['Decreases','Increases'],ylabel='Correct direction (%)',xlim=(-.2,1.2),ylim=(35,100),title='(b) Strong ENCODE intervals')
peer=d[d.subset=='peer ENCODE strong'].set_index('measure').loc[['peer','local_shrunk','control_shrunk','rna']]
for j,(_,r) in enumerate(peer.iterrows()):
    c.errorbar(100*r.score,j,xerr=[[100*(r.score-r.lo)],[100*(r.hi-r.score)]],fmt='o',ms=4,color=['#40444a','#147679','#a55031','#40444a'][j],lw=1)
c.set(yticks=range(4),yticklabels=['Peer RNA','+ local CpG','+ distant CpG','Target RNA'],ylim=(3.5,-.5),xlim=(48,100),xlabel='Balanced accuracy (%)',title='(c) Other-tissue forecasts')
a.axhline(50,color='.6',lw=.7,ls=':');b.axhline(50,color='.6',lw=.7,ls=':');c.axvline(50,color='.6',lw=.7,ls=':')
for ax in axes:
    ax.spines[['right','top']].set_visible(False);ax.title.set_size(8);ax.tick_params(labelsize=7)
    ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_direction_figure.{ext}',bbox_inches='tight')
