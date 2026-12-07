"""Score same-methylome CpG gain and loss, fitting thresholds only in hindbrain and midbrain."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
rank=pd.read_table(root/'trajectory_tmem184b_regional_thresholds.tsv').query("level=='stage means' and top")
sites=rank.set_index('direction').pos0
raw=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz')
d=raw[raw.pos0.isin(sites)].pivot(index=['tissue','stage','biosample'],columns='pos0',values='meth')
assert len(d)==42 and not d.isna().any().any()
d=d.rename(columns={sites.gain:'gain',sites.loss:'loss'}).reset_index()
d['loss']=100-d.loss
d['day']=d.stage.str.slice(1).astype(float)
rows=[]
for level in ['stage means','every specimen']:
    g=d.groupby(['tissue','day'],as_index=False)[['gain','loss']].mean() if level=='stage means' else d
    train=g.tissue.isin(['hindbrain','midbrain'])
    prior=train & g.day.lt(13.5)
    target=train & g.day.eq(13.5)
    test_prior=~train & g.day.lt(14.5)
    test_target=~train & g.day.eq(14.5)
    base=g.loss.to_numpy()
    slope=(g.gain-g.loss).to_numpy()
    # Each extreme is linear between pairwise intersections of specimen (or stage-mean) scores.
    vertices={0.,.5,1.}
    for i,j in combinations(range(len(g)),2):
        if slope[i]!=slope[j]:
            w=(base[j]-base[i])/(slope[i]-slope[j])
            if 0<w<1:vertices.add(float(w))
    def score(w):
        v=base+w*slope
        lower,upper=max(v[prior]),min(v[target])
        cut=(lower+upper)/2
        return dict(weight=w,train_width=upper-lower,cutoff=cut,
                    joint_lower=max(lower,max(v[test_prior])),joint_upper=min(upper,min(v[test_target])),
                    fb_prior_margin=cut-max(v[test_prior]),fb_target_margin=min(v[test_target])-cut)
    grid=sorted(vertices)
    for left,right in zip(grid,grid[1:]):
        a,b=score(left),score(right)
        for bounds in [a,b]:
            bounds['margin_difference']=bounds['fb_prior_margin']-bounds['fb_target_margin']
        for metric in ['train_width','fb_prior_margin','fb_target_margin','margin_difference']:
            if a[metric]*b[metric]<0:
                vertices.add(left+(right-left)*(-a[metric])/(b[metric]-a[metric]))
    grid=sorted(vertices)
    values=sorted(set(grid)|{(a+b)/2 for a,b in zip(grid,grid[1:])})
    v=pd.DataFrame([score(w) for w in values]).assign(level=level)
    v['transferred']=(v.train_width>1e-10)&(v.fb_prior_margin>1e-10)&(v.fb_target_margin>=-1e-10)
    v['joint_width']=v.joint_upper-v.joint_lower
    v['best_train']=np.isclose(v.train_width,v.train_width.max(),atol=1e-10,rtol=0)
    rows.append(v)
out=pd.concat(rows)
out.to_csv(root/'trajectory_tmem184b_paired_cutoffs.tsv',sep='\t',index=False)
print(out[out.best_train|out.weight.isin([0,.5,1])].round(3).to_string(index=False))
for level,v in out.groupby('level'):
    z=v[v.transferred];print(level,'any transfer',len(z)>0,'range of sampled solutions',z.weight.min(),z.weight.max())
