"""Show held-out threshold performance and individual methylomes at the leading loss site."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
rank=pd.read_table(root/'trajectory_tmem184b_regional_thresholds.tsv').query("level=='stage means' and train")
calls=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz')
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
fig=plt.figure(figsize=(7.1,4.7),layout='constrained')
upper,lower=fig.subfigures(2,1)
for ax,direction,letter in zip(upper.subplots(1,2),['gain','loss'],'ab'):
    v=rank[rank.direction.eq(direction)]
    margin=np.minimum(v.cut_oriented-v.fb_lower,v.fb_upper-v.cut_oriented)
    ax.axhline(0,color='.55',lw=.8,ls=':')
    ax.scatter(v.margin,margin,c=np.where(v.frozen,'#197575','#999999'),s=17)
    ax.scatter(v.loc[v.top,'margin'],margin[v.top],facecolors='none',edgecolors='#a74821',s=56,lw=1)
    ax.set(xlabel='Training cutoff range (pp)',ylabel='Forebrain cutoff margin (pp)')
    ax.set_title(f'{letter}   Protection {direction} ({len(v)} eligible sites)',loc='left',fontweight='bold')
site,=rank.query("top and direction=='loss'").itertuples()
for ax,t,letter,end in zip(lower.subplots(1,3,sharey=True),['hindbrain','midbrain','forebrain'],'cde',[13.5,13.5,14.5]):
    d=calls[calls.pos0.eq(site.pos0)&calls.tissue.eq(t)].copy()
    d['day']=d.stage.str.slice(1).astype(float)
    ax.axvspan(end-1,end,color='#eee6d4')
    ax.axhline(100-site.cut_oriented,color='.35',ls=':',lw=.8)
    ax.scatter(d.day,d.meth,s=12,facecolor='white',edgecolor='#197575',lw=.8)
    s=d.groupby('day').meth.mean()
    ax.plot(s.index,s,color='#197575',marker='o',ms=3)
    ax.set(ylim=(0,100),xlabel='Embryonic day',xticks=[10.5,12.5,14.5,16.5])
    ax.set_title(f'{letter}   {t.capitalize()}',loc='left',fontweight='bold')
    if letter=='c':ax.set_ylabel('CpG protection (%)')
for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_tmem184b_threshold_figure.{ext}')
