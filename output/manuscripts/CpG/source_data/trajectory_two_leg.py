"""Freeze the strongest two-leg reversal per complete trajectory in ENCODE and score untouched RNA."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
keys=['gene','event','fid','tissue','step']
def main():
    a=pd.read_table(P/'trajectory_predictions.tsv.gz')
    b=pd.read_table(P/'external_trajectory_predictions.tsv.gz')
    d=a.merge(b,on=keys,suffixes=('_e','_x'),validate='one_to_one')
    rows=[]
    for group,v in d.groupby(keys[:-1]):
        v=v.sort_values('step')
        if list(v.step)!=list(range(7)):continue
        y=v.observed_e.to_numpy()
        candidates=[(min(sign*y[i],-sign*y[i+1]),i,sign) for i in range(6) for sign in [1,-1]]
        score,i,sign=max(candidates,key=lambda x:x[0])
        rec=dict(zip(keys[:-1],group),stage=i+1,direction=sign,flagged=bool(v.iloc[i:i+2][['flagged_x','flagged_e']].any().any()))
        for col,label in [('observed_e','discovery'),('observed_x','validation'),('local_pred_e','local'),('control_pred_e','distant')]:
            values=v[col].to_numpy()
            rec[label+'_entry']=sign*values[i];rec[label+'_return']=-sign*values[i+1]
            rec[label]=min(rec[label+'_entry'],rec[label+'_return'])
        rows.append(rec)
    z=pd.DataFrame(rows)
    raw=pd.read_table(P/'external_all_stage_counts.tsv.gz')
    print('stages',raw.stage.unique())
    raw['step']=raw.stage.map({**{f'E{n}.5':n-10 for n in range(10,17)},'P0':7})
    for side in ['left','right']:
        den=raw[side+'_inc']+raw[side+'_skip']
        raw[side]=(100*raw[side+'_inc']/den).where(den>=20)
    raw['psi']=raw[['left','right']].mean(axis=1,skipna=False)
    m=raw.groupby(['event','tissue','step']).psi.agg(['mean','count']).query('count==2')['mean'].to_dict()
    def frozen(r):
        x=[m.get((r.event,r.tissue,i),np.nan) for i in [r.stage-1,r.stage,r.stage+1]]
        return np.min([r.direction*(x[1]-x[0]),r.direction*(x[1]-x[2])])
    z['canonical_validation']=[frozen(r) for r in z.itertuples()]
    z.to_csv(P/'trajectory_two_leg_profiles.tsv',sep='\t',index=False)
    obs=z.drop_duplicates(['event','tissue'])
    assert z.groupby(['event','tissue'])[['stage','direction','discovery','validation']].nunique().max().max()==1
    print('complete',len(obs),obs.gene.nunique())
    for cut in [5,10,15]:
        q=obs[obs.discovery>=cut]
        print(cut,len(q),q.gene.nunique(),(q.validation>0).sum(),(q.validation>=cut).sum())
    q=z[z.discovery>=10]
    print(q[['gene','tissue','fid','stage','direction','discovery','validation','canonical_validation','local','distant','flagged']].round(2).to_string(index=False))
    fig,grid=plt.subplots(2,2,figsize=(7.1,5.1),layout='constrained')
    axes=grid.ravel()
    ax=axes[0]
    ax.scatter(obs.discovery,obs.validation,s=15,color='#637e90',alpha=.65,linewidths=0)
    ax.axhline(0,color='.45',lw=.8);ax.axvline(10,color='.45',ls='--',lw=.8)
    ax.set(xlabel='ENCODE weaker leg (pp)',ylabel='External RNA weaker leg (pp)',title='(a)  Replication of both legs')
    ax=axes[1]
    sub=obs[obs.discovery>=5]
    for cut,color,label in [(False,'#638294','5 to <10 pp'),(True,'#ac5032','10 pp or more')]:
        v=sub[(sub.discovery>=10)==cut]
        ax.scatter(v.validation_entry,v.validation_return,color=color,s=24,label=label)
    ax.axhline(0,color='.45',lw=.8);ax.axvline(0,color='.45',lw=.8)
    ax.set(xlabel='Signed external entry (pp)',ylabel='Signed external return (pp)',title='(b)  Which leg reproduced?')
    ax.legend(frameon=False,fontsize=7,loc='lower right')
    episodes=pd.read_table(P/'trajectory_return_episodes.tsv').drop_duplicates(['event','tissue'])
    sub=episodes[episodes.discovery_pass]
    ax=axes[2];ax.scatter(sub.external,sub.external_gap,color='#638294',s=22)
    v=sub[(sub.gene=='Eml4')&(sub.tissue=='hindbrain')].iloc[0]
    ax.scatter(v.external,v.external_gap,color='#ac5032',s=25)
    ax.annotate('Eml4, hindbrain',(v.external,v.external_gap),xytext=(-6,6),textcoords='offset points',ha='right',fontsize=7)
    ax.axvline(10,lw=.8,ls='--',color='.45');ax.axhline(5,lw=.8,ls='--',color='.45')
    ax.set(title='(c)  Return over flexible intervals',xlabel='External weaker leg (pp)',ylabel='External distance from baseline (pp)')
    ax=axes[3];tr=pd.read_table(P/'trajectory_return_eml4_traces.tsv')
    for fid,c,color,style,label in [(1079,'observed_e','#304659','-','ENCODE RNA'),(1079,'observed_x','#708ab3','--','External RNA'),(1079,'local_pred_e','#167779','-','Upstream CpGs'),(1081,'local_pred_e','#ad5732',':','Downstream CpGs')]:
        u=tr[(tr.fid==fid)&(tr.source==c)]
        ax.plot(range(8),u.change,style,lw=1.5,color=color,marker='o',ms=2.2,label=label)
    ax.set(title='(d)  Eml4 in hindbrain',xlabel='Stage',ylabel='Change since E10.5 (pp)',xticks=range(8),xticklabels=[f'{n}.5' for n in range(10,17)]+['P0'])
    ax.legend(frameon=False,fontsize=6,ncol=2)
    for ax in axes:
        ax.spines[['right','top']].set_visible(False);ax.title.set_fontsize(9);ax.tick_params(labelsize=8)
    for ext in ['pdf','svg']:fig.savefig(P/f'trajectory_two_leg_figure.{ext}')
    plt.close(fig)
if __name__=='__main__':main()
