"""Compare the same complete developmental courses across stages and RNA series."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def run(root):
    key=['gene','event','fid','discovery','tissue','step']
    series=['ENCODE','GSE100685']
    files=['trajectory_predictions.tsv.gz','external_trajectory_predictions.tsv.gz']
    data=[pd.read_table(root/f) for f in files]
    matched=data[0].merge(data[1],on=key,suffixes=('_0','_1'),validate='one_to_one')
    complete=matched[matched.groupby(key[:-1]).step.transform('nunique')==7].copy()
    assert set(complete.step)==set(range(7))
    records=[]
    for i,name in enumerate(series):
        for comparator in ['control','zero']:
            dif=complete[f'local_error_{i}']-complete[f'{comparator}_error_{i}']
            g=complete.assign(diff=dif).groupby(['gene','step'])['diff'].mean()
            records.append(g.rename((name,comparator)))
    scores=pd.concat(records,axis=1).unstack('step').sort_index(axis=1)
    assert scores.notna().all().all()
    rng=np.random.default_rng(20261202)
    n=len(scores)
    weights=rng.multinomial(n,np.full(n,1/n),size=20000)/n
    draws=weights@scores.to_numpy()
    est=scores.mean().to_numpy()
    se=draws.std(axis=0,ddof=1)
    critical=np.quantile(np.max(abs((draws-est)/se),axis=1),.95)
    out=scores.columns.to_frame(index=False)
    out.columns=['series','comparator','step']
    out['effect']=est
    out['lower']=est-critical*se
    out['upper']=est+critical*se
    out['genes']=n
    out['trajectories']=len(complete)//7
    out.to_csv(root/'trajectory_complete_stage_contrasts.tsv',sep='\t',index=False)
    complete[key].to_csv(root/'trajectory_complete_stage_membership.tsv.gz',sep='\t',index=False)
    fig,grid=plt.subplots(2,2,figsize=(7.1,5.65),layout='constrained',sharey='row')
    axes=grid[0]
    for ax,comp,title in zip(axes,['control','zero'],['a   Matched distant CpGs','b   No change in exon usage']):
        for i,name in enumerate(series):
            g=out[(out.series==name)&(out.comparator==comp)]
            color=['#226879','#98592e'][i]
            ax.errorbar(g.step+(i-.5)*.16,g.effect,yerr=[g.effect-g.lower,g.upper-g.effect],fmt=['o','s'][i],
                        color=color,ms=4,capsize=2,lw=1,label=name)
        ax.axhline(0,color='.4',ls=':',lw=.8)
        ax.set_xticks(range(7),['E11.5','E12.5','E13.5','E14.5','E15.5','E16.5','P0'],rotation=40,ha='right')
        ax.set_xlabel('End of interval',size=8);ax.tick_params(labelsize=8)
        ax.set_title(title,loc='left',size=9,weight='bold')
        ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('Local minus comparator absolute error\n(percentage points)',size=8)
    axes[0].legend(fontsize=7,frameon=False)
    from trajectory_complete_amplitude import run as calculate_amplitude
    calculate_amplitude(root)
    amplitude=pd.read_table(root/'trajectory_complete_amplitude.tsv')
    for ax,name,title in zip(grid[1],series,['c   ENCODE','d   GSE100685']):
        d=amplitude[amplitude.series==name]
        for col,marker,color,label in [('raw','o','#402e32','Original local'),
                                      ('aligned','x','#ae5934','Observed direction'),
                                      ('transferred','s','#126976','Scaled local'),
                                      ('distant_transferred','+','#747daa','Scaled distant')]:
            ax.plot(d.step,d[col],marker=marker,color=color,lw=1,ms=4,label=label)
        ax.axhline(0,color='.4',ls=':',lw=.8)
        ax.set_xticks(range(7),['E11.5','E12.5','E13.5','E14.5','E15.5','E16.5','P0'],rotation=40,ha='right')
        ax.set_xlabel('End of interval',size=8);ax.tick_params(labelsize=8)
        ax.set_title(title,loc='left',size=9,weight='bold')
        ax.spines[['top','right']].set_visible(False)
    grid[1,0].set_ylabel('Error minus no-change error\n(percentage points)',size=8)
    grid[1,0].legend(fontsize=6,frameon=False,ncol=2,loc='lower right')
    for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_complete_stage_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
    print(n,complete.tissue.value_counts().div(7),out.round(2).to_string(index=False),sep='\n')
if __name__=='__main__':run(Path(__file__).resolve().parent)

