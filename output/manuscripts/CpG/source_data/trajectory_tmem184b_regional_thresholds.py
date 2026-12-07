"""Freeze a first-crossing methylation cutoff in two neural tissues and test its date in forebrain."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
raw=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz')
tissues=['hindbrain','midbrain','forebrain']
stages=[f'E{d}.5' for d in range(10,17)]
counts=raw.groupby(['pos0','tissue','stage']).size().unstack(['tissue','stage'])
order=pd.MultiIndex.from_product([tissues,stages])
eligible=counts.reindex(columns=order).eq(2).all(axis=1)
assert not raw.duplicated(['pos0','biosample']).any()
sites=eligible.index[eligible]
data=raw[raw.pos0.isin(sites)]
rows=[];dates=[]
for direction in ['gain','loss']:
    oriented=data.assign(value=data.meth if direction=='gain' else 100-data.meth)
    g=oriented.groupby(['pos0','tissue','stage']).value
    for level in ['stage means','every specimen']:
        def grid(v):return v.unstack(['tissue','stage']).loc[sites,order].to_numpy().reshape(-1,3,7)
        hi,lo=(grid(g.mean()),grid(g.mean())) if level=='stage means' else (grid(g.max()),grid(g.min()))
        for early in range(1,7):
            lower=hi[:,:2,:early].max(axis=(1,2))
            upper=lo[:,:2,early].min(axis=1)
            gap=upper-lower
            feasible=gap>1e-10
            cut=(upper+lower)/2
            top=feasible & np.isclose(gap,gap[feasible].max() if feasible.any() else np.inf,atol=1e-10,rtol=0)
            for late in range(1,7):
                f_lower=hi[:,2,:late].max(axis=1)
                f_upper=lo[:,2,late]
                passed=feasible & (cut>f_lower+1e-10) & (cut<=f_upper+1e-10)
                posthoc=np.minimum(upper,f_upper)-np.maximum(lower,f_lower)>1e-10
                dates.append(dict(direction=direction,level=level,early=stages[early],late=stages[late],
                                  train=feasible.sum(),frozen=passed.sum(),refit=posthoc.sum(),top_pass=(top&passed).sum()))
                if (early,late)==(3,4):
                    for i,pos in enumerate(sites):
                        rows.append(dict(direction=direction,level=level,pos0=pos,train_lower=lower[i],train_upper=upper[i],
                                         margin=gap[i],cut_oriented=cut[i],fb_lower=f_lower[i],fb_upper=f_upper[i],
                                         train=feasible[i],top=top[i],frozen=passed[i],refit=posthoc[i]))
out=pd.DataFrame(rows)
out.to_csv(root/'trajectory_tmem184b_regional_thresholds.tsv',sep='\t',index=False)
null=pd.DataFrame(dates)
null.to_csv(root/'trajectory_tmem184b_threshold_date_grid.tsv',sep='\t',index=False)
print(null.query("early=='E13.5' and late=='E14.5'").to_string(index=False))
print(out[out.top].round(2).to_string(index=False))
