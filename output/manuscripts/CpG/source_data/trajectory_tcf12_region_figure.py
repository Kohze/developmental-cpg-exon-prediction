"""Render supplementary figure from the distributed study tables."""
from pathlib import Path
import json
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
SITE=72156447
ST=[f'E{x}.5' for x in range(10,17)]+['P0']
TEAL='#087c79'
RUST='#af5830'
def main():
    read=lambda fn:pd.read_table(HERE/('trajectory_tcf12_region_'+fn))
    d=read('calls.tsv.gz')
    full=d.groupby('pos0').biosample.nunique().eq(36)
    d=d[d.pos0.isin(full[full].index)]
    m=d.groupby(['tissue','pos0','stage']).meth.mean().unstack()
    reg=json.loads((HERE/'trajectory_tcf12_region_ccre.json').read_text())['encodeCcreCombined']
    chip=read('h3k27ac.tsv.gz')
    plt.rcParams.update({'font.size':8,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axes=plt.subplots(2,2,figsize=(7.1,7.4))
    fig.subplots_adjust(left=.095,right=.98,top=.88,bottom=.32,hspace=.7,wspace=.31)
    fig.suptitle('Regional specificity of the Tcf12 methylation excursion',x=.05,y=.97,ha='left',size=13,weight='bold')
    rows=[]
    for i,(t,day) in enumerate([('hindbrain','E13.5'),('midbrain','E14.5')]):
        q=m.loc[t]
        excursion=q[['E10.5','P0']].min(axis=1)-q[day]
        matched=(q[['E10.5','P0']]-q.loc[SITE,['E10.5','P0']]).abs().max(axis=1)<=15
        for pos in q.index:rows.append(dict(tissue=t,stage=day,pos0=pos,excursion=excursion[pos],matched=matched[pos]))
        ax=axes[0,i];x=(q.index-SITE)/1000
        ax.scatter(x,excursion,s=10,color='#b5b8ba');ax.scatter(x[matched],excursion[matched],s=14,color='#343c48')
        for pos,col,marker in [(SITE,TEAL,'D'),(72155941,RUST,'s')]:
            ax.scatter((pos-SITE)/1000,excursion[pos],s=38,color=col,marker=marker,zorder=3)
        ax.axhline(0,color='#777777',lw=.65);ax.set(xlabel='Offset from nominated CpG (kb)',ylabel='Methylation dip (pp)',ylim=(-42,38))
        ax.set_title('('+ 'ab'[i]+')  '+t.capitalize()+' at '+day,loc='left',weight='bold')
        ax=axes[1,i]
        v=chip[(chip.tissue==t)&(chip.region=='profile') & (chip.age==float(day[1:]))]
        for _,w in v.groupby('file'):
            ax.plot((w.start+50-SITE)/1000,w['mean'],color='#706a91',lw=.8,alpha=.55)
        avg=v.groupby('start')['mean'].mean()
        ax.plot((avg.index+50-SITE)/1000,avg,color='#453975',lw=1.6)
        for seg in reg:ax.axvspan((seg['chromStart']-SITE)/1000,(seg['chromEnd']-SITE)/1000,color='#d1c5a5',alpha=.5,lw=0)
        for pos,col in [(SITE,TEAL),(72155941,RUST)]:ax.axvline((pos-SITE)/1000,color=col,ls='--',lw=1)
        ax.set(xlabel='Offset from nominated CpG (kb)',ylabel='H3K27ac fold over control',xlim=(-2.2,2.2))
        ax.set_title('('+ 'cd'[i]+')  '+t.capitalize()+' H3K27ac',loc='left',weight='bold')
    pd.DataFrame(rows).to_csv(HERE/'trajectory_tcf12_region_ranks.tsv',sep='\t',index=False)
    cap=('Supplementary Figure S1. (a,b) CpG protection at the lower of the E10.5 and birth endpoints minus protection at the indicated intermediate stage. Each point is a dyad with depth of at least five in all 36 specimens. Black points match both endpoint values of the nominated site within 15 percentage points. Teal diamonds mark the nominated site and orange squares the comparison site 506 bases away. (c,d) H3K27ac in 100-base windows at the same developmental stages. Thin lines show two biological specimens and thick lines their means. Dashed lines mark the two CpGs in the same colors as above. Shading marks three ENCODE distal enhancer-like elements in the mm10 registry. The nominated CpG lies outside these intervals. Coordinates are relative to mm10 chr9 position 72,156,447 (zero-based).')
    fig.text(.05,.24,textwrap.fill(cap,109),va='top',fontsize=8.5,linespacing=1.42)
    for ext in ['pdf','svg']:fig.savefig(HERE/('trajectory_tcf12_regional_figure.'+ext),bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
if __name__=='__main__':main()
