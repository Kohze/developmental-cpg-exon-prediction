"""Audit the order of three neural transitions and retain the original discovery tissue identity."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def run():
    data=pd.read_table(root/'trajectory_tecr_region_calls.tsv.gz')
    sites=data.groupby('pos0').biosample.nunique()
    m=data[data.pos0.isin(sites[sites==42].index)].groupby(['pos0','tissue','stage']).meth.mean().unstack()
    stages=[f'E{d}.5' for d in range(10,17)]
    loss=-m[stages].diff(axis=1).iloc[:,1:]
    targets={'hindbrain':'E12.5','midbrain':'E13.5','forebrain':'E14.5'}
    score=pd.DataFrame(index=m.index.unique('pos0'))
    for t,target in targets.items():
        z=loss.xs(t,level='tissue')
        score[t+'_loss']=z[target]
        score[t+'_peak']=(z[target]>0)&(z[target]>=z.max(axis=1)-1e-8)
    peaks=[t+'_peak' for t in targets]
    score['all_three']=score[peaks].all(axis=1)
    score['all_loss_min']=score[[t+'_loss' for t in targets]].min(axis=1)
    score.to_csv(root/'trajectory_tecr_three_tissue_sites.tsv',sep='\t')
    print(len(score),score.all_three.sum());print(score[score.all_three].sort_values('all_loss_min',ascending=False).to_string())
    calls=pd.read_table(root/'trajectory_exchange_external_tpm.tsv')
    z=calls[(calls.gene=='ENSMUSG00000031708')&calls.tissue.isin(targets)].copy()
    z=z[z.tpm==z.groupby('gsm').tpm.transform('max')]
    assert z.gsm.is_unique
    z.to_csv(root/'trajectory_tecr_three_tissue_external_leaders.tsv',sep='\t',index=False)
if __name__=='__main__':run()
