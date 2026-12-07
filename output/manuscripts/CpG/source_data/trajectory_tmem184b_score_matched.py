"""Evaluate the frozen two-site Tmem184b score between tissues and within matched replicates."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest

root=Path(__file__).resolve().parent
def table(filename):
    return pd.read_table(root/filename)

key=["tissue","stage","biosample"]
fit,=table("trajectory_tmem184b_paired_cutoffs.tsv").query("level=='stage means' and best_train").itertuples()
sites=table("trajectory_tmem184b_regional_thresholds.tsv").query("level=='stage means' and top").set_index("direction").pos0
raw=table("trajectory_tmem184b_region_calls.tsv.gz")
dna=raw[raw.pos0.isin(sites)].pivot(index=key,columns="pos0",values="meth").rename(columns={sites.gain:"gain",sites.loss:"loss"}).reset_index()
dna["score"]=fit.weight*dna.gain+(1-fit.weight)*(100-dna.loss)
r=table("trajectory_tmem184b_date_precision_counts.tsv").query("series=='ENCODE'")
rna=r.groupby(["tissue","stage","specimen"]).estimate.mean() if "stage" in r else r.groupby(["tissue","age","specimen"]).estimate.mean()
rna=rna.reset_index().rename(columns={"specimen":"biosample","estimate":"inclusion"})
rna["stage"]="E"+rna.age.astype(str)
rna["inclusion"]*=100
d=dna.merge(rna[key+["inclusion"]],on=key,how="left",validate="one_to_one")
d.to_csv(root/"trajectory_tmem184b_score_matched_specimens.tsv",sep="\t",index=False)
rows=[]
for tissue in ("hindbrain","midbrain"):
    for stage in sorted(d.stage.unique()):
        one=d[(d.tissue==tissue)&(d.stage==stage)]
        other=d[(d.tissue=="forebrain")&(d.stage==stage)]
        for col in ("gain","loss","score","inclusion"):
            x=one[col].dropna().to_numpy()
            y=other[col].dropna().to_numpy()
            if len(x) and len(y):
                diffs=x[:,None]-y[None,:]
                rows.append(dict(tissue=tissue,stage=stage,measure=col,mean=diffs.mean(),
                                 minimum=diffs.min(),maximum=diffs.max(),n_tissue=len(x),n_forebrain=len(y)))
contrast=pd.DataFrame(rows)
contrast.to_csv(root/"trajectory_tmem184b_score_tissue_contrasts.tsv",sep="\t",index=False)
print(contrast.query("stage=='E13.5'").round(2).to_string(index=False))
pairs=[]
for (tissue,stage),g in d.dropna().groupby(["tissue","stage"]):
    if len(g)!=2:continue
    a,b=g.sort_values("biosample").itertuples()
    pairs.append(dict(tissue=tissue,stage=stage,a=a.biosample,b=b.biosample,
                      gain=b.gain-a.gain,loss=a.loss-b.loss,score=b.score-a.score,inclusion=b.inclusion-a.inclusion))
p=pd.DataFrame(pairs)
p.to_csv(root/"trajectory_tmem184b_score_within_pairs.tsv",sep="\t",index=False)
for col in ("gain","loss","score"):
    product=p[col]*p.inclusion
    n=(product.abs()>1e-8).sum();agree=(product>1e-8).sum()
    print(col,agree,n,binomtest(agree,n).proportion_ci())
print(d[d.stage.eq("E13.5")].to_string(index=False))
# Intersect the open linear inequalities for all four pairs, using unrounded site values.
ranges=[]
for tissue in ("hindbrain","midbrain"):
    for stage in sorted(d.stage.unique()):
        one=d[(d.tissue==tissue)&(d.stage==stage)]
        other=d[(d.tissue=="forebrain")&(d.stage==stage)]
        lo,hi=0.,1.
        for a in one.itertuples():
            for b in other.itertuples():
                intercept=b.loss-a.loss
                slope=a.gain-b.gain-intercept
                if slope>0:lo=max(lo,-intercept/slope)
                elif slope<0:hi=min(hi,-intercept/slope)
                elif intercept<=0:hi=-1
        ranges.append(dict(tissue=tissue,stage=stage,lower=lo,upper=hi,feasible=lo<hi,
                           frozen_inside=lo<fit.weight<hi))
weights=pd.DataFrame(ranges)
weights.to_csv(root/"trajectory_tmem184b_score_weight_ranges.tsv",sep="\t",index=False)
print(weights.query("stage=='E13.5'").round(4).to_string(index=False))
