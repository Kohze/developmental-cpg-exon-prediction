"""Bound the first crossing of a fixed Tmem184b RNA cutoff under junction-count sampling."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta

root=Path(__file__).resolve().parent
event="ENSMUSG00000009035.15:79362885-79363657-79363678-79365284"
thresholds=pd.read_table(root/"trajectory_exchange_tmem184b_threshold_specimens.tsv")
cutoff,=thresholds.cutoff.unique()/100
tissues=["hindbrain","midbrain","forebrain"]
source=pd.read_table(root/"trajectory_exchange_junction_specimens.tsv.gz")
d=source[source.event.eq(event)&source.tissue.isin(tissues)].copy()
d["age"]=d.stage.str[1:].astype(float)
d=d[(d.left_inc+d.skipping>=20)&(d.right_inc+d.skipping>=20)]
assert not d.duplicated(["series","tissue","age","specimen"]).any()
rows=[]
for (series,tissue),trajectory in d.groupby(["series","tissue"]):
    assert set(trajectory.age)==set(np.arange(10.5,17.5,1))
    # Family includes every specimen and both boundaries across all seven stages of this trajectory.
    # Bonferroni allows arbitrary dependence between the two boundary counts.
    per_tail=.05/(4*len(trajectory))
    for (age,specimen),g in trajectory.groupby(["age","specimen"]):
        r,=g.itertuples()
        for side in ["left","right"]:
            k=getattr(r,side+"_inc")
            n=k+r.skipping
            lower=beta.ppf(per_tail,k,n-k+1) if k else 0
            upper=beta.ppf(1-per_tail,k+1,n-k) if k<n else 1
            rows.append(dict(series=series,tissue=tissue,age=age,specimen=specimen,side=side,
                             count=k,n=n,estimate=k/n,lower=lower,upper=upper))
bounds=pd.DataFrame(rows)
bounds.to_csv(root/"trajectory_tmem184b_date_precision_counts.tsv",sep="\t",index=False)
stages=bounds.groupby(["series","tissue","age"])[["estimate","lower","upper"]].mean().reset_index()
stages.to_csv(root/"trajectory_tmem184b_date_precision_stages.tsv",sep="\t",index=False)
dates=[]
for (series,tissue),g in stages.groupby(["series","tissue"]):
    possible=[]
    for r in g.sort_values("age").itertuples():
        if r.upper>=cutoff:
            possible.append(r.age)
        if r.lower>=cutoff:
            break
    may_never=not g.lower.ge(cutoff).any()
    dates.append(dict(series=series,tissue=tissue,observed=g.loc[g.estimate.ge(cutoff),"age"].min(),
                      admissible=",".join(map(str,possible)),may_never_cross=may_never))
out=pd.DataFrame(dates)
out.to_csv(root/"trajectory_tmem184b_date_precision.tsv",sep="\t",index=False)
print(out.to_string(index=False))
print(stages[stages.age.eq(13.5)].to_string(index=False))
# Bound the stage mean directly using independent libraries. Within a library the two
# boundary estimators can be arbitrarily dependent. Cauchy-Schwarz for their MGFs
# gives the squared sub-Gaussian scale below by the triangle inequality.
from math import sqrt, log
mean_rows=[]
for (series,tissue,age),g in bounds.groupby(["series","tissue","age"]):
    scales=g.groupby("specimen").n.apply(lambda n:np.mean(1/np.sqrt(n)))
    scale_sq=np.sum(scales**2)/len(scales)**2
    radius=sqrt(scale_sq*log(2*7/.05)/2)
    est=g.estimate.mean()
    mean_rows.append(dict(series=series,tissue=tissue,age=age,estimate=est,
                          lower=max(0,est-radius),upper=min(1,est+radius),scale_sq=scale_sq))
mean_bounds=pd.DataFrame(mean_rows)
mean_bounds.to_csv(root/"trajectory_tmem184b_date_precision_means.tsv",sep="\t",index=False)
for (series,tissue),g in mean_bounds.groupby(["series","tissue"]):
    earliest=g.loc[g.upper>=cutoff,"age"].min()
    latest=g.loc[g.lower>=cutoff,"age"].min()
    print(series,tissue,earliest,latest)
contrasts=[]
# Fixed E13.5 contrasts, four tests across both series with two-sided simultaneous coverage.
for series,g in mean_bounds[mean_bounds.age.eq(13.5)].groupby("series"):
    by=g.set_index("tissue")
    for tissue in ["hindbrain","midbrain"]:
        delta=by.loc[tissue,"estimate"]-by.loc["forebrain","estimate"]
        radius=sqrt((by.loc[tissue,"scale_sq"]+by.loc["forebrain","scale_sq"])*log(2*4/.05)/2)
        contrasts.append(dict(series=series,tissue=tissue,delta=delta,lower=delta-radius,upper=delta+radius))
con=pd.DataFrame(contrasts)
con.to_csv(root/"trajectory_tmem184b_date_precision_contrasts.tsv",sep="\t",index=False)
print(con.round(3).to_string(index=False))
