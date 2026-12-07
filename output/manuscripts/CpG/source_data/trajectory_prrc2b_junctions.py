"""Audit whether the Prrc2b prediction depends on the junction denominator."""
import pandas as pd
import numpy as np
from trajectory_test import HERE,STAGES
def main():
    raw=pd.read_table(HERE/'external_all_stage_counts.tsv.gz').query("gene=='Prrc2b'").copy()
    assert raw.event.nunique()==1 and raw.left_skip.equals(raw.right_skip)
    for side in ['left','right']:
        raw[side+'_named']=raw[side+'_inc']+raw[side+'_skip']
        raw[side+'_other']=raw[side+'_total']-raw[side+'_named']
    ex=pd.read_table(HERE/'external_trajectory_predictions.tsv.gz').query('fid==1270')
    v=raw[raw[['left_named','right_named']].min(axis=1)>=20].copy()
    for col,den in [('canonical','named'),('all','total')]:
        v[col]=50*(v.left_inc/v['left_'+den]+v.right_inc/v['right_'+den])
    a=v.groupby(['tissue','stage'])[['canonical','all']].mean()[v.groupby(['tissue','stage']).size()==2]
    rows=[]
    for t in ex.itertuples():
        i,j=(t.tissue,STAGES[t.step]),(t.tissue,STAGES[t.step+1])
        if i not in a.index or j not in a.index:continue
        for mode,obs in (a.loc[j]-a.loc[i]).items():
            if mode=='all':assert abs(obs-t.observed)<.001
            rows.append(dict(mode=mode,tissue=t.tissue,step=t.step,obs=obs,zero=abs(obs),local=abs(t.local_pred-obs),control=abs(t.control_pred-obs)))
    d=pd.DataFrame(rows);d.to_csv(HERE/'trajectory_prrc2b_junction_audit.tsv',sep='\t',index=False)
    print(d.groupby(['mode','tissue'])[['zero','local','control']].mean().groupby('mode').mean(),d.groupby('mode').size(),raw[['left_inc','left_skip','left_other','right_inc','right_other']].sum())
if __name__=='__main__':main()
