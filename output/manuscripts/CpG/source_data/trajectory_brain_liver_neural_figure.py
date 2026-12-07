"""Compare fetal exon direction with independent neuronal and knockout contrasts."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
v=pd.read_table(root/'trajectory_brain_liver_neural_comparisons.tsv').dropna(subset=['development_direction']).copy()
v['order']=v.sorted_mean*v.development_direction
v=v.sort_values('order',ascending=False,na_position='last')
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,3,figsize=(7.1,7.15),sharey=True,layout='constrained')
for ax,metric,title in zip(axes,['sorted','cortex','hippocampus'],['a   Sorted cortex','b   Cortex','c   Hippocampus']):
    left=v[metric+'_left']*v.development_direction
    right=v[metric+'_right']*v.development_direction
    y=np.arange(len(v))
    ax.hlines(y,left,right,color='.55',lw=.8)
    ax.scatter(left,y-.10,s=14,marker='o',color='#126b73',label='Left boundary')
    ax.scatter(right,y+.10,s=15,marker='^',color='#a25231',label='Right boundary')
    for j in np.flatnonzero(left.isna()):
        ax.text(1,j,'low depth',va='center',color='.45',fontsize=7)
    ax.axvline(0,color='.45',lw=.75,ls=':')
    ax.set(yticks=y,yticklabels=v.gene,xlim=(-14,77),xticks=[0,20,40,60])
    ax.grid(axis='y',color='.92',lw=.5)
    ax.set_title(title,loc='left',fontweight='bold')
    ax.set_xlabel('Neuron − progenitor (pp)' if metric=='sorted' else 'Control − knockout (pp)')
axes[0].invert_yaxis()
axes[0].legend(loc='lower right',frameon=False,fontsize=7)
fig.supxlabel('Effects oriented to the fetal brain change',fontsize=9)
for ext in ['pdf','svg']:
    fig.savefig(root/f'trajectory_brain_liver_neural_figure.{ext}')
