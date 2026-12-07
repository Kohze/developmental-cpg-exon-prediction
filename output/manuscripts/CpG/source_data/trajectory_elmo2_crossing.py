"""Compare Elmo2 transition timing at fixed levels and relative to each tissue's excursion."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
AGES=np.arange(10.5,17)
RNA={'ENCODE','external'}

def crossing(values,level):
    """First upward crossing, treating a series already above threshold as left-censored."""
    if values[0]>=level:return np.nan
    ups=np.flatnonzero((values[:-1]<level)&(values[1:]>=level))
    if not len(ups):return np.nan
    i=ups[0]
    return AGES[i]+(level-values[i])/(values[i+1]-values[i])

def timing(values,feature,rule,cut):
    direction=1 if feature in RNA else -1
    v=values*direction
    if rule=='absolute':
        threshold=cut*direction
    else:
        end=v.max() if rule=='to_extreme' else v[-1]
        if end<=v[0]:return np.nan
        threshold=v[0]+cut*(end-v[0])
    return crossing(v,threshold)

def run():
    data=pd.read_table(ROOT/'trajectory_elmo2_window_specimens.tsv')
    rows=[]
    for feature,q in data.groupby('feature'):
        groups=[]
        for tissue in ['forebrain','midbrain']:
            vals=[q.loc[(q.tissue==tissue)&(q.stage=='E'+str(age)),'value'].to_numpy() for age in AGES]
            groups.append((np.array([v.mean() for v in vals]),list(map(np.array,product(*vals)))))
        for rule,cuts in [('absolute',[30,40,50]),('to_extreme',[.25,.5,.75]),('to_endpoint',[.25,.5,.75])]:
            for cut in cuts:
                mean=[timing(v,feature,rule,cut) for v,_ in groups]
                individual=[np.array([timing(v,feature,rule,cut) for v in vv]) for _,vv in groups]
                gap=individual[1][:,None]-individual[0][None,:]
                total=gap.size;gap=gap[np.isfinite(gap)]
                rows.append(dict(feature=feature,rule=rule,threshold=cut,forebrain=mean[0],midbrain=mean[1],mid_minus_fore=mean[1]-mean[0],choices=total,evaluable=len(gap),fore_first=(gap>1e-8).sum(),mid_first=(gap< -1e-8).sum(),min_gap=gap.min() if len(gap) else np.nan,max_gap=gap.max() if len(gap) else np.nan))
    tab=pd.DataFrame(rows)
    tab.to_csv(ROOT/'trajectory_elmo2_crossing_scores.tsv',sep='\t',index=False)
    print(tab[tab.feature.isin(['ENCODE','external','AB','B'])&(tab.threshold.isin([.5,40]))].round(2).to_string(index=False))
if __name__=='__main__':run()
