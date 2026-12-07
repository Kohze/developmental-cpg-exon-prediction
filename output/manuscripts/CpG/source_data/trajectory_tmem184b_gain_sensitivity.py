"""Check specimen choices, read depths and regional averaging at the Tmem184b gain."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
def run(root):
    data=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz')
    scores=pd.read_table(root/'trajectory_tmem184b_region_timing.tsv')
    hit=scores[(scores.direction=='gain')&(scores.early_rank==1)].pos0.item()
    complete=scores.pos0.unique()
    d=data[data.pos0.isin(complete)].copy()
    stages=[f'E{day}.5' for day in range(10,17)]
    records=[]
    for radius in [0,100,250,1000,5000]:
        g=d[d.pos0.eq(hit)] if radius==0 else d[(d.pos0-hit).abs().between(1,radius)]
        if g.empty:continue
        n=g.pos0.nunique()
        profiles=g.groupby(['tissue','stage','biosample']).meth.mean().reset_index()
        for tissue,target in [('hindbrain',3),('midbrain',3),('forebrain',4)]:
            v=profiles[profiles.tissue==tissue].sort_values(['stage','biosample']).meth.to_numpy().reshape(7,2)
            avg=np.diff(v.mean(axis=1))
            peaks=[]
            for choice in product([0,1],repeat=7):
                delta=np.diff(v[np.arange(7),choice])
                peaks.append(delta[target-1]>0 and delta[target-1]>=delta.max()-1e-8)
            records.append(dict(radius=radius,sites=n,tissue=tissue,mean_gain=avg[target-1],peak_rank=1+int(np.sum(avg>avg[target-1]+1e-8)),specimen_choices=sum(peaks),total_choices=len(peaks)))
    out=pd.DataFrame(records)
    out.to_csv(root/'trajectory_tmem184b_gain_sensitivity.tsv',sep='\t',index=False)
    print(out.round(2).to_string(index=False))
    h=d[d.pos0==hit].copy()
    print('depth',h.depth.min(),h.depth.max())
    h['weighted']=h.depth*h.meth
    sums=h.groupby(['tissue','stage'])[['weighted','depth']].sum()
    print(((sums.weighted/sums.depth).unstack()[stages].diff(axis=1)).round(2).to_string())
if __name__=='__main__':run(Path(__file__).resolve().parent)
