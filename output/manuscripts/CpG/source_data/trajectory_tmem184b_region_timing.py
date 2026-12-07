"""Audit signed CpG changes around Tmem184b for the two fixed neural exchange dates."""
from pathlib import Path
import numpy as np
import pandas as pd
def run(root):
    data=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz')
    t=['hindbrain','midbrain','forebrain'];days=[f'E{d}.5' for d in range(10,17)]
    complete=data.groupby('pos0').biosample.nunique().eq(42)
    d=data[data.pos0.isin(complete[complete].index)].copy()
    assert not d.duplicated(['pos0','biosample']).any()
    idx=pd.MultiIndex.from_product([t,days])
    groups=d.groupby(['pos0','tissue','stage']).meth
    def grid(s):return s.unstack(['tissue','stage']).reindex(columns=idx).to_numpy().reshape(-1,3,7)
    levels=grid(groups.mean());positions=np.sort(d.pos0.unique())
    change=np.diff(levels,axis=2)
    scores=[];background=[]
    for direction,sign in [('loss',-1),('gain',1)]:
        shifts=sign*change
        peak=(shifts>=shifts.max(axis=2,keepdims=True)-1e-8)&(shifts>0)
        least=(grid(groups.min())[:,:,1:]-grid(groups.max())[:,:,:-1] if sign==1 else grid(groups.min())[:,:,:-1]-grid(groups.max())[:,:,1:])
        same=peak[:,0,2]&peak[:,1,2]
        fb=peak[:,2,3]
        values=shifts[:,[0,1,2],[2,2,3]]
        gap=least[:,[0,1,2],[2,2,3]]
        s=pd.DataFrame(dict(pos0=positions,direction=direction,hb_change=values[:,0],mb_change=values[:,1],fb_change=values[:,2],early_peak_both=same,late_peak=fb,three_peak=same&fb,worst_specimen_gap=gap.min(1),discovery_amplitude=values[:,:2].min(1),weakest_amplitude=values.min(1)))
        s['early_rank']=s.discovery_amplitude.where(same).rank(ascending=False,method='min')
        scores.append(s)
        for early in range(6):
            for late in range(6):
                hits=peak[:,0,early]&peak[:,1,early]&peak[:,2,late]
                background.append((direction,days[early+1],days[late+1],hits.sum()))
    out=pd.concat(scores,ignore_index=True)
    out.to_csv(root/'trajectory_tmem184b_region_timing.tsv',sep='\t',index=False)
    pd.DataFrame(background,columns=['direction','early_stage','forebrain_stage','sites']).to_csv(root/'trajectory_tmem184b_date_background.tsv',sep='\t',index=False)
    for k,g in out.groupby('direction'):
        print(k,len(g),'two',sum(g.early_peak_both),'three',sum(g.three_peak),'all separated',sum(g.three_peak&(g.worst_specimen_gap>0)))
        print(g[(g.early_rank==1)|g.three_peak].round(2).sort_values('weakest_amplitude',ascending=False).head(10).to_string(index=False))
if __name__=='__main__':run(Path(__file__).resolve().parent)
