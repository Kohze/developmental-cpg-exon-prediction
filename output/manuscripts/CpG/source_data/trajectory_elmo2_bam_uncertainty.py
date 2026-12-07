"""Read-sampling sensitivity for the two competing midbrain Elmo2 methylation losses."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
def run():
    data=pd.read_table(ROOT/'trajectory_elmo2_bam_filter_counts.tsv')
    data=data[(data.tissue=='midbrain')&data.site.isin(['A','B'])&data.age.isin([12.5,13.5,14.5,15.5])]
    rows=[]
    for rule,v in data.groupby('rule'):
        v=v.sort_values(['age','biosample','site'])
        assert v.groupby('age').size().eq(4).all()
        coef=v.age.map({12.5:.25,13.5:-.25,14.5:-.25,15.5:.25}).to_numpy()
        obs=coef@v.pct
        for effective in [1,.5]:
            rng=np.random.default_rng(20261202)
            protected=effective*v.protected.to_numpy()
            other=effective*(v.depth-v.protected).to_numpy()
            draws=rng.beta(protected+.5,other+.5,size=(50000,len(v)))@coef*100
            lo,hi=np.quantile(draws,[.025,.975])
            rows.append(dict(rule=rule,effective_depth_fraction=effective,observed_margin=obs,lower=lo,upper=hi,fraction_positive=np.mean(draws>0)))
    d=pd.DataFrame(rows);d.to_csv(ROOT/'trajectory_elmo2_bam_read_uncertainty.tsv',sep='\t',index=False)
    print(d.round(2).to_string(index=False))
def crossing_check():
    data=pd.read_table(ROOT/'trajectory_elmo2_bam_filter_counts.tsv')
    rows=[]
    for rule,v in data[data.site=='B'].groupby('rule'):
        for threshold in [30,40,50]:
            def crossing(values):
                if values[0]<=threshold:return np.nan
                for i,(before,after) in enumerate(zip(values,values[1:])):
                    if before>threshold>=after:
                        return 11.5+i+(threshold-before)/(after-before)
                return np.nan
            means={};choices={}
            for tissue,h in v.groupby('tissue'):
                values=[g.pct.to_numpy() for _,g in h.groupby('age')]
                assert len(values)==6 and all(len(pair)==2 for pair in values)
                means[tissue]=crossing(np.mean(values,axis=1))
                choices[tissue]=np.array([crossing(z) for z in product(*values)])
            delta=choices['midbrain'][:,None]-choices['forebrain'][None,:]
            rows.append(dict(rule=rule,threshold=threshold,forebrain=means['forebrain'],midbrain=means['midbrain'],total=delta.size,evaluable=np.isfinite(delta).sum(),forebrain_first=(delta>0).sum()))
    result=pd.DataFrame(rows)
    result.to_csv(ROOT/'trajectory_elmo2_bam_crossings.tsv',sep='\t',index=False)
    print(result.round(2).to_string(index=False))
if __name__=='__main__':
    run()
    crossing_check()
