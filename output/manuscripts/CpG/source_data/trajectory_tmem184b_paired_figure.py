"""Display transfer and retrospective separation for the paired Tmem184b score."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
data=pd.read_table(root/'trajectory_tmem184b_paired_cutoffs.tsv')
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
fig=plt.figure(figsize=(7.1,5.2),layout='constrained')
upper,lower=fig.subfigures(2,1,height_ratios=[1.15,1])
axes=upper.subplots(1,2,sharey=True)
for ax,level,letter in zip(axes,['stage means','every specimen'],'ab'):
    v=data[data.level.eq(level)].sort_values('weight')
    fb=v[['fb_prior_margin','fb_target_margin']].min(axis=1)
    ax.axhline(0,color='.55',lw=.8,ls=':')
    ax.plot(v.weight,v.train_width,color='.4',ls='--',label='Training cutoff range')
    ax.plot(v.weight,fb,color='#a14821',label='Frozen cutoff margin in forebrain')
    ax.plot(v.weight,v.joint_width,color='#21716d',label='Range after three-tissue refit')
    chosen=v[v.best_train].iloc[0]
    ax.axvline(chosen.weight,color='.65',ls=':',lw=.8)
    ax.set(xlabel='Weight on gain site',xlim=(0,1))
    ax.set_title(f'{letter}   {level.capitalize()}',loc='left',fontweight='bold')
axes[0].set_ylabel('Score difference (percentage points)')
axes[0].legend(frameon=False,fontsize=6.5,loc='lower left')
stages=pd.read_table(root/'trajectory_tmem184b_paired_tissue_stages.tsv')
rna_cut,=pd.read_table(root/'trajectory_exchange_tmem184b_threshold_specimens.tsv').cutoff.unique()
pair_cut=data.query("level=='stage means' and best_train").cutoff.item()
for ax,t,letter in zip(lower.subplots(1,3,sharey=True),['neural tube','heart','limb'],'cde'):
    v=stages[stages.tissue.eq(t)].set_index('day').reindex(np.arange(10.5,17))
    ax.axhline(0,color='.55',ls=':',lw=.8)
    ax.plot(v.index,v.score-pair_cut,color='#21716d',marker='s',ms=3,label='CpG pair')
    ax.plot(v.index,v.rna-rna_cut,color='#a14821',marker='o',ms=3,label='Exon inclusion')
    ax.set(title='',xticks=[10.5,12.5,14.5,16.5],xlabel='Embryonic day',ylim=(-45,24))
    ax.set_title(f'{letter}   {t.capitalize()}',loc='left',fontweight='bold')
    if letter=='c':
        ax.set_ylabel('Points above cutoff')
        ax.legend(frameon=False,fontsize=6,loc='lower right')
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_tmem184b_paired_figure.{ext}')
