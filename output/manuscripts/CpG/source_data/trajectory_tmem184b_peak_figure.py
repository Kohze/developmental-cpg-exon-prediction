"""Draw interval-specific rates and specimen-choice support side by side."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def run(root):
    d=pd.read_table(root/'trajectory_tmem184b_peak_choices.tsv')
    d['support']=100*d.peak_choices/d.total_choices
    order=pd.MultiIndex.from_product([['hindbrain','midbrain','forebrain'],['ENCODE','GSE100685','WGBS']])
    fig=plt.figure(figsize=(7.1,5.75),layout='constrained')
    grid=fig.add_gridspec(2,6,height_ratios=[1.6,1])
    axes=[fig.add_subplot(grid[0,:3]),fig.add_subplot(grid[0,3:])]
    axes[1].tick_params(labelleft=False)
    for ax,col,limits,cmap,title in zip(axes,['mean_change','support'],[(-40,40),(0,100)],['RdBu_r','Blues'],
                                        ['a   Mean change (points)','b   Choices with largest gain (%)']):
        m=d.pivot(index=['tissue','series'],columns='end',values=col).reindex(order)
        im=ax.imshow(m,aspect='auto',vmin=limits[0],vmax=limits[1],cmap=cmap)
        for i,j in np.ndindex(m.shape):
            val=m.iloc[i,j]
            rgb=im.cmap(im.norm(val))[:3]
            lum=np.dot(rgb,[.2126,.7152,.0722])
            ax.text(j,i,f'{val:.0f}' if col=='support' else f'{val:.1f}',ha='center',va='center',
                    color='white' if lum<.52 else '#151515',size=7)
        ax.set_xticks(range(len(m.columns)),m.columns,rotation=35,ha='right',size=7)
        ax.set_yticks(range(9),[f'{t.capitalize()}  {s}' for t,s in order],size=7)
        ax.set_xlabel('End of one-day interval',size=8)
        ax.set_title(title,loc='left',size=9,weight='bold')
        for boundary in [2.5,5.5]:ax.axhline(boundary,color='black',lw=1)
        ax.tick_params(length=0)
    strand=pd.read_table(root/'trajectory_tmem184b_bed_strands.tsv')
    stages=[f'E{day}.5' for day in range(10,17)]
    for i,tissue in enumerate(['hindbrain','midbrain','forebrain']):
        ax=fig.add_subplot(grid[1,2*i:2*i+2])
        end=4 if tissue=='forebrain' else 3
        ax.axvspan(end-1,end,color='#eeeadd',zorder=0)
        for side,color,marker,label in [('+','#17727c','o','Plus strand'),('-','#a65132','s','Minus strand')]:
            g=strand[(strand.tissue==tissue)&(strand.strand==side)]
            v=g.groupby('stage').pct.agg(['mean','count']).reindex(stages)
            y=v['mean'].where(v['count']==2)
            ax.plot(range(7),y,marker=marker,color=color,ms=3,lw=.9,label=label)
        ax.set(ylim=(-2,102),yticks=[0,25,50,75,100],xticks=range(7),xticklabels=stages)
        ax.tick_params(labelsize=7);ax.tick_params(axis='x',rotation=40)
        ax.set_title('cde'[i]+'   '+tissue.capitalize(),loc='left',size=9,weight='bold')
        ax.spines[['top','right']].set_visible(False)
        if i==0:
            ax.set_ylabel('Protected calls (%)',size=8)
            ax.legend(frameon=False,fontsize=6,loc='lower left')
        else:ax.tick_params(labelleft=False)
    for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_tmem184b_peak_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':run(Path(__file__).resolve().parent)
