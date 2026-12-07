"""Show support for replicated RNA contrasts and conditional forecast agreement."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parent
data = pd.read_table(root/'trajectory_replicated_contrast_events.tsv')
summary = pd.read_table(root/'trajectory_replicated_contrast_summary.tsv')
eligible = data.replicated_magnitude >= 15
tab = data.assign(qualified=eligible).groupby(['pair','step']).qualified.agg(['sum','size'])
n = tab['size'].unstack().reindex(columns=range(7))
k = tab['sum'].unstack().reindex_like(n)
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(7.1,7.35),layout='constrained')
grid=fig.add_gridspec(3,2,height_ratios=[1,1.12,.63],width_ratios=[1.05,1])
a,b,c=fig.add_subplot(grid[0,:]),fig.add_subplot(grid[1,0]),fig.add_subplot(grid[1,1])
a.imshow(k/n, cmap='Blues', vmin=0, vmax=1, aspect='auto')
for row,col in np.ndindex(n.shape):
    total=n.iloc[row,col]
    if pd.notna(total):
        hit=k.iloc[row,col]
        a.text(col,row,f'{hit:.0f}/{total:.0f}',ha='center',va='center',color='white' if hit/total>.55 else '#222')
a.set(yticks=range(6),yticklabels=n.index,xticks=range(7),xticklabels=['E11.5','E12.5','E13.5','E14.5','E15.5','E16.5','P0'],xlabel='End of developmental interval')
a.set_title('a   Replicated RNA differences of at least 15 percentage points',loc='left',fontweight='bold')
for i,(label,col,marker,text) in enumerate([('local','#186b6a','o','Local CpG'),('distant','#a7522a','s','Distant CpG'),('other_gene','#625387','^','Other gene')]):
    g=summary[summary.predictor==label]
    x=g.threshold+(i-1)*.32
    b.vlines(x,100*g.low,100*g.high,color=col)
    b.scatter(x,100*g.agreement,color=col,marker=marker,s=26,label=text)
b.axhline(50,color='.55',ls=':',lw=.8)
b.set(xticks=[5,10,15],xticklabels=['5 pp\n243 contrasts','10 pp\n96 contrasts','15 pp\n40 contrasts'],
      xlabel='Minimum RNA difference (pp)',ylabel='Directional agreement (%)',ylim=(35,92))
b.set_title('b   Forecast agreement',loc='left',fontweight='bold')
b.legend(loc='upper left',fontsize=7,frameon=False)
components=pd.read_table(root/'trajectory_replicated_contrast_tissue_components.tsv')
for label,marker,color,series in [('enc','o','#186b6a','ENCODE'),('ext','^','#a7522a','GSE100685')]:
    c.scatter(components['liver_'+label].abs(),components['brain_'+label].abs(),s=19,
              marker=marker,edgecolor=color,facecolor='none',alpha=.8,label=series)
lim=components[['liver_enc','brain_enc','liver_ext','brain_ext']].abs().max().max()+2
c.plot([0,lim],[0,lim],ls=':',lw=.85,color='.55')
c.set(xlabel='Absolute liver change (pp)',ylabel='Absolute brain change (pp)',xlim=(-2,lim),ylim=(-2,lim),aspect='equal')
c.set_title('c   Tissue contributions',loc='left',fontweight='bold')
c.legend(loc='lower right',fontsize=7,frameon=False)
d=fig.add_subplot(grid[2,:])
dates=pd.read_table(root/'trajectory_strain_tissue_pair_dates.tsv').set_index('relation').loc[['same interval','adjacent','disjoint']]
y=100*dates.replicated/dates.eligible
d.barh(range(3),y,color=['#286c73','#5d9397','#98b9bc'],height=.54)
for j,row in enumerate(dates.itertuples()):
    d.text(y.iloc[j]+.3,j,f'{row.replicated}/{row.eligible}',va='center',fontsize=8)
d.set(yticks=range(3),yticklabels=['Same interval','One shared stage','No shared stages'],xlabel='Contrasts with a replicated RNA difference of at least 15 pp (%)',xlim=(0,18))
d.invert_yaxis()
d.set_title('d   Timing relative to discovery in another tissue',loc='left',fontweight='bold')
for ext in ['pdf','svg']:
    fig.savefig(root/f'trajectory_replicated_contrast_figure.{ext}')
