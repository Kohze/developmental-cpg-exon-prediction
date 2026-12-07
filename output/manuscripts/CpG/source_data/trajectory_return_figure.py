"""Observed eight-stage RNA and DNA values for the two relaxed return candidates."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
def plot(folder,output):
    z=pd.read_table(folder/'trajectory_return_specimen_series.tsv')
    stages=[f'E{n}.5' for n in range(10,17)]+['P0']
    fig,axes=plt.subplots(3,2,figsize=(7.1,6.8),layout='constrained')
    for j,(gene,tissue,turn) in enumerate([('Ktn1','hindbrain',2),('Tcf12','midbrain',4)]):
        for i,sources in enumerate([['ENCODE','External'],['Local CpG','Distant CpG']]):
            ax=axes[i,j]
            for x in [1,turn,5]:ax.axvline(x,lw=.6,ls=':',color='.70',zorder=0)
            for xoff,source,col,mark,style in zip([-.07,.07],sources,['#274f6c','#8395ac'] if i==0 else ['#147779','#ad5732'],['o','^'],['-','--']):
                d=z[(z.gene==gene)&(z.source==source)].copy()
                d['x']=d.stage.map(stages.index)
                assert len(d)==16 and d.groupby('x').size().eq(2).all()
                ax.scatter(d.x+xoff,d.value,marker=mark,color=col,s=12,alpha=.58,linewidths=0)
                m=d.groupby('x').value.mean()
                ax.plot(m.index+xoff,m,style,color=col,lw=1.35,label=source)
            ax.set(ylim=(0,100),yticks=[0,25,50,75,100],xticks=range(8),xticklabels=[f'{n}.5' for n in range(10,17)]+['P0'],ylabel='Cassette inclusion (%)' if i==0 else 'Protected CpG calls (%)',xlabel='Stage')
            ax.set_title(f'({"abcd"[2*i+j]})   {gene}, {tissue}',loc='left',size=10,weight='bold')
            ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=7)
            ax.legend(frameon=False,fontsize=6,ncol=2,loc='lower center')
    uncertainty=pd.read_table(folder/'trajectory_return_site_uncertainty.tsv')
    for j,gene in enumerate(['Ktn1','Tcf12']):
        ax=axes[2,j]
        ax.axhline(0,color='.55',lw=.8)
        for offset,weight,marker,color,label in [(-.075,1,'o','#147779','Recorded depth'),(.075,.5,'s','#72567c','Half depth')]:
            u=uncertainty[(uncertainty.gene==gene)&(uncertainty.source=='Local CpG')&(uncertainty.depth_weight==weight)].set_index('leg').loc[['entry','return']]
            ax.errorbar(np.arange(2)+offset,u['median'],yerr=[u['median']-u.lower,u.upper-u['median']],fmt=marker,color=color,ms=4,capsize=3,lw=1.1,label=label)
        ax.set(xticks=[0,1],xticklabels=['Entry','Return'],ylabel='Signed methylation change (pp)',xlim=(-.48,1.48),ylim=(-24,52))
        ax.set_title(f'({"ef"[j]})   {gene}, read-depth sensitivity',loc='left',size=10,weight='bold')
        ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=7)
        if j==0:ax.legend(frameon=False,fontsize=6,ncol=2,loc='upper center')
    for ext in ['pdf','svg']:fig.savefig(output/f'figure_13.{ext}',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)
if __name__=='__main__':
    folder=Path(__file__).resolve().parent
    out=folder.parent if folder.name=='source_data' else folder.parents[2]/'output/manuscripts/CpG'
    with plt.rc_context({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none'}):plot(folder,out)
