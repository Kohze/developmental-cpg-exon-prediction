import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from pathlib import Path
root=Path(__file__).resolve().parent
def run():
    data=pd.read_table(root/'trajectory_tecr_pair_states.tsv')
    estimates=[]
    tests=[]
    for (neighbor,tissue),g in data.groupby(['neighbor','tissue']):
        end={'hindbrain':12.5,'midbrain':13.5,'forebrain':14.5}[tissue]
        sub=g[g.age.isin([end-1,end])].copy()
        if sub.n.min()<1:continue
        sub['ind00']=(sub.p00+sub.p01)*(sub.p00+sub.p10)/100
        sub['excess']=sub.p00-sub.ind00
        obs=sub.groupby('age')[['p00','ind00','excess']].mean()
        dif=obs.loc[end]-obs.loc[end-1]
        estimates.append(dict(neighbor=neighbor,tissue=tissue,end=end,obs_change=dif.p00,independent_change=dif.ind00,excess_change=dif.excess))
        for age,s in sub.groupby('age'):
            prob=np.ones(1);minimum=total=0
            for r in s.itertuples():
                a=r.n00+r.n01;b=r.n00+r.n10
                k=np.arange(max(0,a+b-r.n),min(a,b)+1)
                prob=np.convolve(prob,hypergeom.pmf(k,r.n,a,b))
                minimum+=k[0];total+=r.n00
            tests.append(dict(neighbor=neighbor,tissue=tissue,age=age,n=s.n.sum(),obs00=total,p_greater=min(1.,prob[total-minimum:].sum()),mean_excess=s.excess.mean()))
    out=pd.DataFrame(estimates);out.to_csv(root/'trajectory_tecr_pair_independence.tsv',sep='\t',index=False)
    t=pd.DataFrame(tests);t.to_csv(root/'trajectory_tecr_pair_cooccurrence.tsv',sep='\t',index=False)
    print(out.round(2).to_string(index=False));print(t[t.neighbor==83622271].round(4).to_string(index=False))
if __name__=='__main__':run()
