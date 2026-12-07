"""Display sorted methylation coverage and the full held-out hindbrain trajectory."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/'trajectory_brain_liver_sorted_dna_features.tsv').dropna(subset=['sorted_mean','local','distant'])
g=data.groupby('gene')[['local','distant']].mean().sort_values('local')
time=pd.read_table(root/'trajectory_fez2_hindbrain_intervals.tsv')
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(7.1,5.7),layout='constrained')
grid=fig.add_gridspec(2,2,width_ratios=[.85,1.3],height_ratios=[1,.72])
a,b,c=fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])
y=np.arange(len(g))
a.hlines(y,g.local,g.distant,color='.7',lw=1)
for field,color,marker in [('local','#19686c','o'),('distant','#a65431','s')]:
    a.scatter(g[field],y,s=19,color=color,marker=marker,label=field.capitalize())
a.axvline(0,color='.55',ls=':',lw=.8)
a.set(yticks=y,yticklabels=g.index,xlabel='Oriented protection change (pp)')
a.set_title('a   Sorted cortical cells',loc='left',fontweight='bold')
a.legend(loc='upper left',frameon=False)
for col,offset,color,marker,label in [('protection_loss',-.17,'#19686c','s','CpG protection loss'),
                                       ('ENCODE',0,'#a65431','o','Inclusion gain, ENCODE'),
                                       ('GSE100685',.17,'#61578a','^','Inclusion gain, GSE100685')]:
    b.scatter(time.step+offset,time[col],s=22,color=color,marker=marker,label=label)
b.axhline(0,color='.55',ls=':',lw=.8)
b.axvspan(1.63,2.37,color='#efeade',zorder=0)
b.set(xticks=time.step,xticklabels=time.ending_stage,xlabel='Stage at end of interval',ylabel='Change (percentage points)',ylim=(-19,45))
b.tick_params(axis='x',rotation=40)
b.set_title('b   Fez2 in held-out hindbrain',loc='left',fontweight='bold')
b.legend(loc='upper right',fontsize=7,frameon=False)
shared=pd.read_table(root/'trajectory_fez2_timing_shared.tsv')
columns=['local_same','local_prior','distant_same','distant_prior','unchanged']
for series,color,marker,offset in [('ENCODE','#a65431','o',-.07),('GSE100685','#61578a','^',.07)]:
    frame=shared[shared.series.eq(series)].assign(unchanged=0.)
    errors=frame[columns].sub(frame.observed,axis=0).abs().groupby(frame.tissue).mean().mean()
    c.scatter(np.arange(len(columns))+offset,errors,s=25,color=color,marker=marker,label=series)
c.set(xticks=range(5),xticklabels=['Local, same day','Local, prior day','Distant, same day','Distant, prior day','Unchanged inclusion'],
      ylabel='Mean absolute error (pp)',ylim=(0,16))
c.set_title('c   Timing forecasts on ten shared prenatal intervals',loc='left',fontweight='bold')
c.legend(loc='lower left',frameon=False,ncol=2)
for ext in ['pdf','svg']:
    fig.savefig(root/f'trajectory_brain_liver_sorted_dna_figure.{ext}')
