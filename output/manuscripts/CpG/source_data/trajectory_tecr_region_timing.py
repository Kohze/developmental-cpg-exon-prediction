"""Compare locally measured methylation timing against dates fixed by the Tecr RNA ranks."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
up,down=83622279,83565534
tissues=['hindbrain','forebrain']
stages=[f'E{a}.5' for a in range(10,17)]
dates=[2,4]  # endpoints in stages
def run():
    data=pd.read_table(root/'trajectory_tecr_region_calls.tsv.gz')
    neural=data[data.tissue.isin(tissues)]
    available=neural.groupby('pos0').biosample.nunique()
    sites=available[available==28].index
    v=neural[neural.pos0.isin(sites)].copy()
    v['rep']=v.groupby(['pos0','tissue','stage']).biosample.rank().astype(int)-1
    sample=v.pivot(index='pos0',columns=['tissue','stage','rep'],values='meth')
    out=pd.DataFrame(index=sites)
    windows=[]
    for t,day,other in zip(tissues,dates,dates[::-1]):
        a=sample[t].reindex(columns=pd.MultiIndex.from_product([stages,[0,1]])).to_numpy().reshape(len(sites),7,2)
        loss=-np.diff(a.mean(axis=2),axis=1)
        out[t+'_loss']=loss[:,day-1]
        out[t+'_own_advantage']=loss[:,day-1]-loss[:,other-1]
        out[t+'_peak']=(loss[:,day-1]>0)&(loss[:,day-1]>=loss.max(axis=1)-1e-8)
        out[t+'_min_loss']=a[:,day-1,:].min(axis=1)-a[:,day,:].max(axis=1)
        paths=np.array(list(product([0,1],repeat=7)))
        trials=-np.diff(a[:,np.arange(7),paths],axis=2)
        out[t+'_fraction_paths']=((trials[:,:,day-1]>0)&(trials[:,:,day-1]>=trials.max(axis=2)-1e-8)).mean(axis=1)
        for radius in [100,250,500,1000,2500,5000,10000]:
            mask=(abs(sites-up)<=radius)&(sites!=up)
            if not mask.any():continue
            region=a[mask].mean(axis=0)
            changes=-np.diff(region.mean(axis=1))
            windows.append(dict(tissue=t,radius=radius,neighbors=mask.sum(),loss=changes[day-1],peak_stage=stages[changes.argmax()+1],
                                other_day_loss=changes[other-1],advantage=changes[day-1]-changes[other-1]))
    out['both']=out.hindbrain_peak & out.forebrain_peak
    out['weakest_loss']=out[['hindbrain_loss','forebrain_loss']].min(axis=1)
    out['weakest_advantage']=out[['hindbrain_own_advantage','forebrain_own_advantage']].min(axis=1)
    out['path_fraction']=out.hindbrain_fraction_paths*out.forebrain_fraction_paths
    out.to_csv(root/'trajectory_tecr_region_scores.tsv',sep='\t')
    w=pd.DataFrame(windows);w.to_csv(root/'trajectory_tecr_region_windows.tsv',sep='\t',index=False)
    print(out.loc[[up,down]].T)
    for name,g in [('locus',out),('10kb',out[abs(out.index-up)<=10000]),('1kb',out[abs(out.index-up)<=1000])]:
        print(name,len(g),int(g.both.sum()),'robust separation',sum(g.both&(g.hindbrain_min_loss>0)&(g.forebrain_min_loss>0)),'min loss rank',1+(g.weakest_loss>g.loc[up,'weakest_loss']).sum())
        print(g[g.both].assign(distance=lambda a:abs(a.index-up)).nsmallest(4,'distance')[['weakest_loss','weakest_advantage','path_fraction','distance']])
    print(w.round(2).to_string(index=False))
if __name__=='__main__':run()
