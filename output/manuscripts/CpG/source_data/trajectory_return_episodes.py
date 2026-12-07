"""Freeze multi-interval return episodes in ENCODE, then evaluate RNA and paired CpG forecasts."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
def run():
    k=['gene','event','fid','tissue','step']
    z=pd.read_table(P/'trajectory_predictions.tsv.gz').merge(pd.read_table(P/'external_trajectory_predictions.tsv.gz'),on=k,suffixes=('_e','_x'),validate='one_to_one')
    rows=[]
    for group,g in z.groupby(k[:-1]):
        g=g.sort_values('step')
        if list(g.step)!=list(range(7)):continue
        pos=np.vstack([np.zeros(4),np.cumsum(g[['observed_e','observed_x','local_pred_e','control_pred_e']].to_numpy(),axis=0)])
        best=None
        for i,j,h in combinations(range(8),3):
            if abs(pos[h,0]-pos[i,0])>5:continue
            for sign in [1,-1]:
                a=sign*(pos[j]-pos[i]);b=sign*(pos[j]-pos[h]);score=min(a[0],b[0])
                # Prefer shorter episodes and earlier starting stages when scores tie.
                key=(round(score,6),i-h,-i,-j)
                if best is None or key>best[0]:best=(key,i,j,h,sign,a,b)
        if best is None:continue
        _,i,j,h,sign,a,b=best
        r=dict(zip(k[:-1],group),start=i,turn=j,stop=h,direction=sign)
        for t,aa,bb in zip(['discovery','external','local','distant'],a,b):
            r[t]=min(aa,bb);r[t+'_gap']=abs(aa-bb)
            r[t+'_pass']=min(aa,bb)>=10 and abs(aa-bb)<=5
        rows.append(r)
    out=pd.DataFrame(rows);out.to_csv(P/'trajectory_return_episodes.tsv',sep='\t',index=False)
    assert out.groupby(['event','tissue'])[['start','turn','stop','discovery','external']].nunique().max().max()==1
    obs=out.drop_duplicates(['event','tissue']);q=obs[obs.discovery_pass]
    print('has baseline',len(obs),'pass',len(q),'direction',(q.external>0).sum(),'full',q.external_pass.sum())
    print(q[['gene','tissue','start','turn','stop','discovery','external','external_gap','external_pass']].round(1).to_string(index=False))
    print(out[out.discovery_pass & out.external_pass][['gene','tissue','fid','local','local_gap','distant','distant_gap']].round(1).to_string(index=False))
    from trajectory_test import A,age,STAGES
    y=z[(z.gene=='Eml4') & (z.tissue=='hindbrain')].copy()
    traces=[]
    for fid,g in y.groupby('fid'):
        g=g.sort_values('step')
        for c in ['observed_e','observed_x','local_pred_e','control_pred_e']:
            for day,v in enumerate(np.r_[0,g[c].cumsum()]):
                traces.append(dict(stage=STAGES[day],fid=fid,source=c,change=v))
    pd.DataFrame(traces).to_csv(P/'trajectory_return_eml4_traces.tsv',sep='\t',index=False)
    event=y.event.iat[0]
    meta=pd.read_table(A/'rna_manifest.tsv').query("assay=='polyA plus RNA-seq' and tissue=='hindbrain'").copy()
    meta['stage']=meta.stage.map(age)
    enc=pd.concat([pd.read_table(A/name) for name in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
    enc=enc[enc.event==event].merge(meta,on='biosample')
    ext=pd.read_table(P/'external_all_stage_counts.tsv.gz')
    ext=ext[(ext.event==event)&(ext.tissue=='hindbrain')].copy()
    from itertools import product
    reps=[]
    for name,q in [('ENCODE',enc),('external',ext),('external_canonical',ext)]:
        q=q.copy()
        for side in ['left','right']:
            inc=q[side+('_inclusion' if name=='ENCODE' else '_inc')]
            den=inc+q.skipping if name=='ENCODE' else q[side+'_total'] if name=='external' else inc+q[side+'_skip']
            q[side]=(100*inc/den).where(den>=20)
        q['psi']=q[['left','right']].mean(axis=1,skipna=False)
        selected=[q.loc[q.stage==STAGES[k],'psi'].dropna().to_numpy() for k in [0,2,3]]
        assert all(len(v)==2 for v in selected)
        for start,peak,end in product(*selected):
            reps.append(dict(source=name,start=start,peak=peak,end=end,entry=peak-start,exit=peak-end,gap=abs(end-start)))
    rr=pd.DataFrame(reps);rr.to_csv(P/'trajectory_return_eml4_replicates.tsv',sep='\t',index=False)
    print(rr.groupby('source')[['entry','exit','gap']].agg(['min','max','mean']).round(2))
if __name__=='__main__':run()
