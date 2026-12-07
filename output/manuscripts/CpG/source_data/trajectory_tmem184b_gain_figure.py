"""Three-tissue specificity of the Tmem184b-associated CpG gain."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def run(root):
    scores=pd.read_table(root/'trajectory_tmem184b_region_timing.tsv').query("direction=='gain'")
    site=scores.loc[scores.early_rank.eq(1),'pos0'].item()
    calls=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz').query('pos0==@site')
    sense=pd.read_table(root/'trajectory_tmem184b_gain_sensitivity.tsv')
    fig,axes=plt.subplots(2,2,figsize=(7.1,5.25),layout='constrained')
    a,b,c,d=axes.flat
    ordered=scores.sort_values('pos0')
    a.scatter((ordered.pos0-79363657)/1000,ordered.weakest_amplitude,s=6,color='.68',alpha=.6)
    three=ordered[ordered.three_peak]
    a.scatter((three.pos0-79363657)/1000,three.weakest_amplitude,s=16,color='#267580')
    a.axvline(0,color='.45',lw=.8,ls=':')
    a.scatter((site-79363657)/1000,three.loc[three.pos0==site,'weakest_amplitude'],marker='D',color='#aa512e',s=28)
    a.set(xlabel='Position relative to cassette start (kb)',ylabel='Smallest exchange-day gain (points)')
    stages=[f'E{day}.5' for day in range(10,17)]
    for (t,k),col in zip([('hindbrain',3),('midbrain',3),('forebrain',4)],['#267580','#72608c','#ab562f']):
        g=calls[calls.tissue==t]
        b.scatter(g.stage.map(stages.index),g.meth,s=9,color=col,alpha=.6,lw=0)
        mean=g.groupby('stage').meth.mean().reindex(stages)
        b.plot(range(7),mean,color=col,lw=1,label=t.capitalize())
        b.plot([k-1,k],mean.iloc[k-1:k+1],color=col,lw=3)
        v=sense[sense.tissue==t].set_index('radius').reindex([0,250,1000,5000])
        c.plot(range(4),v.mean_gain,'o-',color=col,ms=3,lw=.9)
    b.set(xticks=range(7),xticklabels=stages,ylabel='Protected calls (%)',ylim=(0,100))
    b.tick_params(axis='x',rotation=35);b.legend(frameon=False,fontsize=6,ncol=3,loc='upper center')
    c.axhline(0,color='.5',lw=.65,ls=':')
    c.set(xticks=range(4),xticklabels=['Focal','250 bp','1 kb','5 kb'],ylabel='Exchange-day gain (points)',xlabel='Radius excluding focal dyad')
    g=scores[scores.early_peak_both].sort_values('early_rank')
    d.scatter(g.early_rank,g.fb_change,s=16,facecolors='none',edgecolors='.45')
    h=g[g.late_peak]
    d.scatter(h.early_rank,h.fb_change,s=19,color='#267580')
    d.scatter(g.iloc[0].early_rank,g.iloc[0].fb_change,marker='D',s=30,color='#aa512e')
    d.axhline(0,color='.45',lw=.7,ls=':')
    d.set(xlabel='Rank from hindbrain and midbrain',ylabel='Forebrain exchange-day gain (points)')
    for ax,title in zip(axes.flat,['a   Regional CpG gains','b   Specimens at chr15:79,354,783','c   Neighboring CpGs','d   Forebrain timing after site ranking']):
        ax.set_title(title,loc='left',size=8,weight='bold')
        ax.tick_params(labelsize=7)
        ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
        ax.spines[['top','right']].set_visible(False)
    for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_tmem184b_gain_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':run(Path(__file__).resolve().parent)
