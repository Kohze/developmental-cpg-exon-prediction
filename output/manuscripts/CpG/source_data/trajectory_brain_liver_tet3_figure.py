"""Plot the Tet3 contrasts and individual Fez2 libraries in GSE67245."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
effects=pd.read_table(root/'trajectory_brain_liver_tet3_effects.tsv')
complete=effects.pivot(index='gene',columns='activity',values='average').dropna()
data=pd.read_table(root/'trajectory_brain_liver_tet3_counts.tsv.gz').query("gene=='Fez2'").copy()
for side in ['left','right']:
    data[side]=100*data[side+'_inc']/(data[side+'_inc']+data[side+'_skip'])
data['usage']=data[['left','right']].mean(axis=1)
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.55),layout='constrained')
conditions=['control','TTX','Bicuculin']
labels=['Vehicle','TTX','Bicuculline']
for gene,row in complete.iterrows():
    color='#ae5128' if gene=='Fez2' else '.77'
    a.plot(range(3),row[conditions],lw=1.8 if gene=='Fez2' else .7,color=color,
           marker='o' if gene=='Fez2' else None,ms=3,zorder=3 if gene=='Fez2' else 1)
a.axhline(0,color='.45',lw=.8,ls=':')
a.set(xticks=range(3),xticklabels=labels,ylabel='Knockdown minus control inclusion (pp)')
a.set_title('a   Twenty covered cassette exons',loc='left',fontweight='bold')
for i,condition in enumerate(conditions):
    for offset,sh,col,m in [(-.12,'scramble','#19686c','o'),(.12,'shTet3','#ae5128','^')]:
        v=data[data.sample_title.str.startswith('RNAseq_'+condition+'_'+sh+'_')].usage.to_numpy()
        b.scatter(i+offset+np.linspace(-.025,.025,len(v)),v,color=col,marker=m,s=19,
                  label=sh if i==0 else None)
        b.hlines(v.mean(),i+offset-.09,i+offset+.09,color=col,lw=1)
b.set(xticks=range(3),xticklabels=labels,ylabel='Fez2 inclusion (%)')
b.set_title('b   Fez2 by RNA library',loc='left',fontweight='bold')
b.legend(loc='best',fontsize=7,frameon=False)
for ext in ['pdf','svg']:
    fig.savefig(root/f'trajectory_brain_liver_tet3_figure.{ext}')
