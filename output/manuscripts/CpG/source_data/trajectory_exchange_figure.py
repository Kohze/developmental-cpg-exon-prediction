"""Draw the main cross-tissue transcript-exchange figure from distributed source tables."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D

def plot(root,dest):
    panel=pd.read_table(root/'trajectory_exchange_matched_timing.tsv')
    x=pd.read_table(root/'trajectory_exchange_external_audit.tsv')
    raw=pd.read_table(root/'trajectory_exchange_external_tpm.tsv')
    fig=plt.figure(figsize=(7.35,8.05),layout='constrained')
    grid=fig.add_gridspec(3,2,height_ratios=[1.4,1,1])
    heat,score,tecr,sec,cpg,regional=[fig.add_subplot(g) for g in grid]
    records=[]
    alias={'forebrain':'FB','hindbrain':'HB','midbrain':'MB','heart':'HT'}
    for (gene,t1,t2),g in x.groupby(['gene','t1','t2']):
        assert len(g)==2
        vals=[]
        for tissue in [t1,t2]:
            r=g[g.tissue==tissue].iloc[0]
            for role in ['before','after']:
                vals.append(0 if r[role+'_n']==0 else 2 if r[role+'_concordant'] else 1)
        records.append((f'{gene}  {alias[t1]}/{alias[t2]}',vals))
    arr=np.array([v for _,v in records])
    im=heat.imshow(arr,aspect='auto',cmap=ListedColormap(['#d5d5d5','#e7c89c','#226870']),norm=BoundaryNorm([-.5,.5,1.5,2.5],3))
    heat.set(yticks=np.arange(len(records)),yticklabels=[n for n,_ in records],xticks=range(4),xticklabels=['Early\nbefore','Early\nafter','Late\nbefore','Late\nafter'])
    heat.axvline(1.5,color='white',lw=2)
    heat.legend(handles=[Line2D([],[],marker='s',ls='',color=c,label=l) for c,l in [('#226870','Agrees'),('#e7c89c','Differs'),('#d5d5d5','Missing')]],frameon=False,ncol=3,fontsize=6,loc='upper center',bbox_to_anchor=(.5,-.10),columnspacing=.6,handletextpad=.1)
    heat.set_yticks(np.arange(len(records)-1)+.5,minor=True);heat.grid(axis='y',which='minor',color='white',lw=.7)
    heat.tick_params(which='both',length=0,labelsize=7)
    cols=['local_own_minus_swapped','distant_own_minus_swapped']
    genes=panel.groupby(['gene','event','t1','t2','old','new'])[cols].mean().groupby(['gene','event']).mean().groupby('gene').mean()
    delta=(genes[cols[0]]-genes[cols[1]]).sort_values()
    score.axvline(0,color='.45',lw=1,ls=':')
    score.hlines(np.arange(len(delta)),0,delta,color='#afbbbc')
    score.scatter(delta,np.arange(len(delta)),color='#226870',s=17)
    score.set(yticks=range(len(delta)),yticklabels=delta.index,xlabel='Local minus distant timing contrast (pp)')
    for ax,gene in [(tecr,'Tecr'),(sec,'Sec22a')]:
        subset=panel[(panel.gene==gene)&panel.t1.isin(['forebrain','hindbrain'])&panel.t2.isin(['forebrain','hindbrain'])].iloc[0]
        gm=raw[raw.gene==subset.event.split('.')[0]].copy()
        piv=gm.pivot(index=['tissue','stage','gsm'],columns='transcript',values='tpm')
        y=(100*(piv[subset.new.split('.')[0]]-piv[subset.old.split('.')[0]])/piv.sum(axis=1)).rename('share').reset_index()
        for tissue,col,mark,off in [('hindbrain','#226870','o',-.07),('forebrain','#a54e23','s',.07)]:
            v=y[y.tissue==tissue]
            tick=[f'E{d}.5' for d in range(10,17)]+['P0']
            for j,st in enumerate(tick):
                values=v.loc[v.stage==st,'share']
                ax.scatter(j+off+np.linspace(-.04,.04,len(values)),values,color=col,s=9,alpha=.55,marker=mark)
            mean=v.groupby('stage').share.mean().reindex(tick)
            ax.plot(np.arange(8)+off,mean,color=col,label=tissue.capitalize(),lw=1.25)
            day=subset.day1 if tissue==subset.t1 else subset.day2
            ax.plot([day-1+off,day+off],mean.iloc[day-1:day+1],color=col,lw=3.6,solid_capstyle='round')
        ax.axhline(0,color='.55',lw=.8,ls=':')
        ax.set(xticks=range(8),xticklabels=tick,ylabel='New minus old (% of gene TPM)')
        ax.tick_params(axis='x',rotation=40)
    tecr.legend(frameon=False,fontsize=7)
    windows=pd.read_table(root/'trajectory_tmem184b_chromosome_windows.tsv.gz')
    fixed=windows[(windows.early_day==13)&(windows.direction==1)]
    target=fixed[fixed.start.eq(79338657)].iloc[0]
    calls=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz')
    calls=calls[calls.pos0.eq(target.pos0)]
    days=[f'E{d}.5' for d in range(10,17)]
    for tissue,color,k in [('hindbrain','#226870',3),('midbrain','#72608c',3),('forebrain','#a54e23',4)]:
        g=calls[calls.tissue==tissue]
        mean=g.groupby('stage').meth.mean().reindex(days)
        cpg.scatter(g.stage.map(days.index),g.meth,s=6,color=color,alpha=.55)
        cpg.plot(range(7),mean,color=color,lw=1,label=tissue.capitalize())
        cpg.plot([k-1,k],mean.iloc[k-1:k+1],color=color,lw=3)
    cpg.set(xticks=range(7),xticklabels=days,ylabel='Protected calls (%)',ylim=(0,100))
    cpg.tick_params(axis='x',rotation=40)
    cpg.legend(fontsize=6,frameon=False,ncol=3,loc='upper center',columnspacing=.4,handlelength=1)
    other=fixed[(fixed.start-target.start).abs()>1000000]
    for match,col,lab in [(False,'.75','Other forebrain peak day'),(True,'#226870','Forebrain peak at E14.5')]:
        v=other[other.forebrain_peak.eq(match)]
        regional.scatter(v.min_early,v.forebrain_change,color=col,s=5,alpha=.65,lw=0,label=lab)
    regional.scatter(target.min_early,target.forebrain_change,facecolor='#bd581d',edgecolor='black',lw=.6,s=38,marker='D',label='Tmem184b')
    regional.axvline(target.weakest,color='.45',lw=.65,ls=':')
    regional.axhline(target.weakest,color='.45',lw=.65,ls=':')
    regional.set(xlabel='Smaller E13.5 gain in HB and MB (points)',ylabel='E14.5 forebrain gain (points)')
    regional.legend(fontsize=5.5,frameon=False,loc='lower right')
    for ax,title in [(cpg,'e   Tmem184b CpG protection'),(regional,'f   Chr15 regional winners'),(heat,'a   External leader at each endpoint'),(score,'b   Correct versus exchanged dates'),(tecr,'c   Tecr in external RNA'),(sec,'d   Sec22a in external RNA')]:
        ax.set_title(title,loc='left',size=9,weight='bold')
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=7)
        ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    for ext in ['pdf','svg']:fig.savefig(dest/f'figure_14.{ext}',bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
