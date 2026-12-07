"""Score independent knockout changes against the original boundary directions."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
original=pd.read_table(root/"fn1_all_cassette_screen.tsv").set_index("event")
source=pd.read_table(root/"fn1_all_cassette_external_panel.tsv.gz")
scores=[]
for study,target in [("SRP151926","DKO"),("SRP187461","Suz12KO")]:
    d=source[source.study.eq(study)&source.group.isin(["WT",target])].copy()
    min_depth=d.groupby("event")[["left_total","right_total"]].min().min(axis=1)
    result=original[["gene"]].copy()
    result["minimum_depth"]=min_depth
    for side in ["left","right"]:
        usage=100*d[side+"_inc"]/d[side+"_total"].replace(0,np.nan)
        means=d.assign(usage=usage).groupby(["event","group"]).usage.mean().unstack()
        complete=d.assign(measured=usage.notna()).groupby("event").measured.all()
        result[side+"_external"]=(means[target]-means.WT).where(complete)
        result[side+"_discovery"]=original[side+"_ko"]-original[side+"_wt"]
        result[side+"_oriented"]=result[side+"_external"]*np.sign(result[side+"_discovery"])
        direction=result[side+"_discovery"].apply(np.sign)
        limits=d.assign(oriented=usage*d.event.map(direction)).groupby(["event","group"]).oriented.agg(["min","max"])
        result[side+"_worst_pair"]=(limits["min"].unstack()[target]-limits["max"].unstack().WT).where(complete)
    result["study"]=study
    result["comparison"]=target
    result["eligible"]=(min_depth>=20)&result.left_discovery.ne(0)&result.right_discovery.ne(0)
    result["weaker"]=result[["left_oriented","right_oriented"]].min(axis=1,skipna=False)
    result["rank"]=result.weaker.where(result.eligible).rank(ascending=False,method="min")
    scores.append(result)
out=pd.concat(scores).reset_index()
out.to_csv(root/"fn1_all_cassette_external_knockout_scores.tsv",sep="\t",index=False)
hits=pd.read_table(root/"fn1_all_cassette_distance_holdouts.tsv").query("rank<=2").event.unique()
print(out[out.event.isin(hits)][["study","gene","minimum_depth","left_external","right_external","weaker","rank"]].round(1).to_string(index=False))
print(out.groupby("study").eligible.sum())
