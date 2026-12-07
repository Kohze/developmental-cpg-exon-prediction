"""Build a reference of SRRM4-sensitive cassettes without using fetal switch days."""
from pathlib import Path
import numpy as np
import pandas as pd
from fn1_screen import A,HERE,PREV,count_study
def main():
    intervals=pd.read_table(A/'all_switches_dec01/daily_all_junction_intervals.tsv.gz')
    panel=pd.read_table(PREV/'annotated_events.tsv')
    panel=panel[panel.event.isin(intervals.event)]
    assert len(panel)==1255
    m=pd.read_table(A.parent/'microexon_paper/srrm4_run_manifest.tsv')
    cache=HERE/'trajectory_elmo2_srrm4_panel_counts.tsv.gz'
    if not cache.exists():
        raw=count_study('SRP053440',panel).merge(m[['rail_id','genotype','rep','tissue']],on='rail_id',validate='many_to_one')
        cols=[s+'_'+k for s in ['left','right'] for k in ['inc','skip','total']]
        raw.groupby(['gene','event','tissue','genotype','rep'])[cols].sum().reset_index().to_csv(cache,sep='\t',index=False)
    d=pd.read_table(cache)
    for s in ['left','right']:
        den=d[s+'_inc']+d[s+'_skip'];d[s]=(100*d[s+'_inc']/den).where(den>=20)
    g=d.groupby(['gene','event','tissue','genotype'])[['left','right']].agg(['mean','min','max','count'])
    a,b=[g.xs(x,level='genotype') for x in ['Control','KO']]
    ok=(a.xs('count',level=1,axis=1)==2).all(1)&(b.xs('count',level=1,axis=1)==2).all(1)
    loss=a.xs('mean',level=1,axis=1)-b.xs('mean',level=1,axis=1)
    gap=a.xs('min',level=1,axis=1)-b.xs('max',level=1,axis=1)
    out=pd.DataFrame({'eligible':ok,'weakest_loss':loss.min(1),'weakest_gap':gap.min(1)}).reset_index()
    out.to_csv(HERE/'trajectory_elmo2_srrm4_panel_effects.tsv.gz',sep='\t',index=False)
    agg=out.groupby(['gene','event']).agg(eligible=('eligible','all'),loss=('weakest_loss','min'),gap=('weakest_gap','min')).reset_index()
    cols=[]
    # Restrict to complete, fixed membership throughout both fetal trajectories.
    dates=[11.5,12.5,13.5,14.5,15.5]
    tiss=['forebrain','midbrain']
    q=intervals[intervals.assay.eq('polyA plus RNA-seq')&intervals.tissue.isin(tiss)&intervals['first'].isin(dates)]
    q=q.assign(delta=(q.left_delta+q.right_delta)/2)
    x=q.pivot(index=['gene','event'],columns=['tissue','first'],values='delta').dropna().groupby('gene').mean()
    for threshold in [10,15,20]:
        sel=agg[agg.eligible&(agg.loss>=threshold)&(agg.gap>0)&agg.gene.ne('Elmo2')]
        byevent=q[q.event.isin(sel.event)].pivot(index=['gene','event'],columns=['tissue','first'],values='delta').dropna().groupby('gene').mean()
        print(threshold,len(sel),len(byevent))
        for t in tiss:
            for age in dates:
                cols.append(dict(threshold=threshold,tissue=t,age=age,genes=len(byevent),median=byevent[t,age].median(),mean=byevent[t,age].mean(),background=x.drop('Elmo2')[t,age].median()))
        if threshold==15:byevent.stack([0,1]).rename('delta').to_csv(HERE/'trajectory_elmo2_srrm4_reference_genes.tsv',sep='\t')
    out=pd.DataFrame(cols);out.to_csv(HERE/'trajectory_elmo2_srrm4_reference.tsv',sep='\t',index=False)
    print(out[out.threshold==15].to_string(index=False))
if __name__=='__main__':main()
