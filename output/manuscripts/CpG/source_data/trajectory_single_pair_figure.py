"""Compare the Tecr mixing constraint with out-of-tissue performance across eligible exons."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
z=pd.read_table(root/'trajectory_single_pair_tecr.tsv')
f=z[z.omitted=='none'].set_index('tissue')
d=pd.read_table(root/'trajectory_single_pair_predictions.tsv.gz')
v=d[(d.gene=='Tecr')&d.step.isin([1,2])].groupby('tissue')[['local_pred_a','local_pred_b']].sum()
fig=plt.figure(figsize=(7.1,6.65),layout='constrained')
gs=fig.add_gridspec(3,2,width_ratios=[1,1.08]);a=fig.add_subplot(gs[0,0]);b=fig.add_subplot(gs[1,0]);c=fig.add_subplot(gs[:2,1])
colors={'forebrain':'#137478','hindbrain':'#625c92','liver':'#ad5032'}
for ax,xx in [(a,np.linspace(0,1,501)),(b,np.linspace(.594,.621,250))]:
    for tissue,row in v.iterrows():
        ax.plot(xx,xx*row.local_pred_a+(1-xx)*row.local_pred_b,lw=1.5,color=colors[tissue],label=tissue.capitalize())
    r=f.iloc[0]
    ax.axhline(0,color='.45',lw=.6)
    ax.axvspan(r.sign_lower,r.sign_upper,color='#c8d1d1',alpha=.7,zorder=0)
    ax.axvline(r.downstream_weight,color='.35',ls=':',lw=1)
    ax.set_xlim(xx.min(),xx.max());ax.set_ylabel('Predicted change (pp)')
a.set_ylim(-20,10);a.legend(frameon=False,fontsize=6,ncol=3,loc='lower center',columnspacing=.7,handlelength=1)
b.set(ylim=(-.24,.24),xlabel='Weight on downstream CpG')
s=pd.read_table(root/'trajectory_single_pair_scores.tsv')
s=s[(s.subset=='all')&(s.baseline=='local_pred_pair_shrunk')].set_index('comparator')
items=[('local_pred_best','Selected site'),('local_pred_equal','Equal pair'),('local_pred_fit','Fitted pair'),('local_pred_single_shrunk','Scaled site'),('control_pred_pair_shrunk','Scaled distant pair'),('zero','Zero change')]
for j,(key,label) in enumerate(items):
    row=s.loc[key];c.errorbar(row.difference,j,xerr=[[row.difference-row.lo],[row.hi-row.difference]],fmt='o',ms=4,color='#137478',lw=1)
c.axvline(0,color='.45',ls=':',lw=.8);c.set(yticks=range(len(items)),yticklabels=[label for _,label in items],ylim=(len(items)-.5,-.5),xlabel='Scaled local pair minus comparator\nabsolute error (pp)')
dax=fig.add_subplot(gs[2,0]);eax=fig.add_subplot(gs[2,1])
fixed=pd.read_table(root/'trajectory_state_interaction_penalties.tsv').groupby('penalty')[['additive','interaction']].mean()
for col,marker,color in [('additive','o','#4c5057'),('interaction','s','#147678')]:
    dax.plot(range(len(fixed)),fixed[col],marker=marker,color=color,lw=1,ms=3,label=col.capitalize())
dax.set(xticks=range(4),xticklabels=['0.01','0.1','1','10'],xlabel='Ridge penalty',ylabel='External error (pp)')
dax.legend(frameon=False,fontsize=6)
scores=pd.read_table(root/'trajectory_state_interaction_scores.tsv').query("subset=='all'").set_index('comparator')
for j,(key,label) in enumerate([('local_additive','Additive'),('distant_interaction','Distant interaction'),('zero','Zero change')]):
    row=scores.loc[key];eax.errorbar(row.difference,j,xerr=[[row.difference-row.lo],[row.hi-row.difference]],fmt='o',ms=4,color='#147678')
eax.set(yticks=[0,1,2],yticklabels=['Additive','Distant interaction','Zero change'],ylim=(2.6,-.6),xlabel='Local interaction minus comparator\nabsolute error (pp)')
eax.axvline(0,color='.45',ls=':',lw=.8)
for ax,head in [(a,'(a) Tecr across mixing weights'),(b,'(b) Near the change in sign'),(c,'(c) External RNA over 20 genes'),(dax,'(d) Fixed penalties'),(eax,'(e) Penalty chosen in training tissues')]:
    ax.set_title(head,loc='left',size=8,weight='bold');ax.spines[['right','top']].set_visible(False)
    ax.tick_params(labelsize=7);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_single_pair_figure.{ext}',bbox_inches='tight')
