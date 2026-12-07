"""Compare the frozen Tcf12 return with nearby sites under identical WGBS preparations."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
def run():
    z=pd.read_table(P/'trajectory_tcf12_region_calls.tsv.gz')
    sites=z.groupby('pos0').biosample.nunique()
    z=z[(z.tissue=='midbrain')&z.pos0.isin(sites[sites==36].index)]
    g=z.groupby(['pos0','stage']).meth.mean().unstack()
    anchor=72156447
    levels=g[['E11.5','E14.5','E15.5']].copy()
    levels['entry']=levels['E11.5']-levels['E14.5']
    levels['return']=levels['E15.5']-levels['E14.5']
    for tol in (5,10,15):
        levels['matched_'+str(tol)]=(levels[['E11.5','E14.5']]-levels.loc[anchor,['E11.5','E14.5']]).abs().max(axis=1)<=tol
    levels.to_csv(P/'trajectory_return_region_levels.tsv',sep='\t')
    q=[z[z.stage==s].pivot(index='pos0',columns='biosample',values='meth') for s in ['E14.5','E15.5']]
    rows=[]
    for group in ['all','matched_5','matched_10','matched_15']:
        sel=levels.index if group=='all' else levels.index[levels[group]]
        control=sel.drop(anchor)
        if not len(control):continue
        for a,b in [('mean','mean')]+list(product(q[0].columns,q[1].columns)):
            delta=levels['return'] if a=='mean' else q[1][b]-q[0][a]
            rows.append(dict(group=group,minimum_sample=a,return_sample=b,controls=len(control),target=delta[anchor],control_median=delta[control].median(),rank=1+(delta[control]>delta[anchor]).sum()))
    result=pd.DataFrame(rows);result.to_csv(P/'trajectory_return_region_rank.tsv',sep='\t',index=False)
    print(result.round(1).to_string(index=False))
    import matplotlib.pyplot as plt
    other=levels.index[levels.matched_5].drop(anchor).item()
    assert other==72156141
    with plt.rc_context({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none'}):
        fig,grid=plt.subplots(2,2,figsize=(7.1,5.1),layout='constrained')
        axes=grid.ravel()
        ax=axes[0]
        ax.scatter((levels.index-anchor)/1000,levels['return'],s=10,color='#82929e',alpha=.65,linewidths=0)
        ax.axhline(0,color='.55',lw=.8)
        ax.set(xlabel='Position relative to nominated CpG (kb)',ylabel='E15.5 minus E14.5 methylation (pp)')
        for k,pos,color in [('Nominated',anchor,'#137579'),('Matched',other,'#a45232')]:
            ax.scatter((pos-anchor)/1000,levels.loc[pos,'return'],s=36,edgecolors='white',linewidths=.6,color=color,zorder=3,label=k)
        ax.legend(frameon=False,fontsize=7)
        ax=axes[1];stages=[f'E{n}.5' for n in range(10,17)]+['P0']
        for pos,off,color,label,style in [(anchor,-.07,'#137579','Nominated','-'),(other,.07,'#a45232','306 bp upstream','--')]:
            u=z[z.pos0==pos].copy();u['x']=u.stage.map(stages.index)
            ax.scatter(u.x+off,u.meth,s=11,color=color,alpha=.6,linewidths=0)
            m=u.groupby('x').meth.mean();ax.plot(m.index+off,m,style,color=color,lw=1.5,label=label)
        ax.set(xticks=range(8),xticklabels=[f'{n}.5' for n in range(10,17)]+['P0'],xlabel='Stage',ylabel='Protected CpG calls (%)',ylim=(0,100))
        ax.legend(frameon=False,fontsize=7)
        wide=pd.read_table(P/'trajectory_return_preprofile_controls.tsv.gz')
        focal=(wide.chrom=='chr9')&(wide.pos0==anchor)
        strict=wide[(~focal)&wide.depth_match&(wide.pre_max_error<=5)].copy()
        ax=axes[2]
        for data,label,col in [(wide[(~focal)&wide.depth_match],'Two stages','#82929e'),(strict,'Five stages','#345d79')]:
            values=np.sort(data['return']);ax.step(values,np.arange(1,len(values)+1)/len(values),where='post',color=col,lw=1.6,label=label)
        ax.axvline(levels.loc[anchor,'return'],ls=':',lw=1.2,color='#137579',label='Nominated')
        ax.set(xlabel='E15.5 minus E14.5 methylation (pp)',ylabel='Cumulative fraction',ylim=(-.02,1.03))
        ax.legend(frameon=False,fontsize=7)
        ax=axes[3];stages=[f'E{n}.5' for n in range(10,17)]+['P0']
        strict['E15.5']=strict['E14.5']+strict['return']
        vals=strict[stages].quantile([.1,.5,.9]);assert strict[stages].count().eq(len(strict)).all()
        ax.fill_between(range(8),vals.loc[.1],vals.loc[.9],alpha=.2,color='#345d79',label='Control 10th to 90th')
        ax.plot(range(8),vals.loc[.5],color='#345d79',ls='--',label='Control median')
        ax.plot(range(8),g.loc[anchor,stages],color='#137579',marker='o',ms=3,label='Nominated')
        ax.axvline(4.5,color='.5',ls=':',lw=.8);ax.set(xticks=range(8),xticklabels=[f'{n}.5' for n in range(10,17)]+['P0'],xlabel='Stage',ylabel='Protected CpG calls (%)',ylim=(0,100))
        ax.legend(frameon=False,fontsize=6,ncol=2)
        for ax,ttl in zip(axes,['(a)   Regional methylation recovery','(b)   Two CpGs in the same specimens','(c)   Recovery at matched autosomal sites','(d)   Five-stage controls across development']):
            ax.set_title(ttl,loc='left',size=10,weight='bold');ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=7)
        for ext in ['pdf','svg']:fig.savefig(P/f'trajectory_return_region_figure.{ext}',bbox_inches='tight',pad_inches=.08)
        plt.close(fig)
if __name__=='__main__':run()
