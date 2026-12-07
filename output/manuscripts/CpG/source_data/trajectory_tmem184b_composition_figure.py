"""Conditional loss-site protection under cortical cell composition scenarios.

DNA contributions are mixture weights. RNA contributions equal those weights
times a class-specific relative junction yield. All constraints are linear at
a fixed bulk inclusion. Every value is expressed as a percentage.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
stem = "trajectory_tmem184b_composition"
classes = ["NSC", "IPC", "PN"]
dna = pd.read_table(root/"trajectory_tmem184b_e145_cortical_scores.tsv")
rna = pd.read_table(root/"trajectory_tmem184b_e145_cortical_rna_summary.tsv")
rna["class"] = rna.group.map({"proliferating progenitor":"NSC", "differentiating progenitor":"IPC", "neuron":"PN"})
bulk = pd.read_table(root/"trajectory_tmem184b_score_matched_specimens.tsv").query("tissue=='forebrain'").dropna(subset=["inclusion","loss"])
d = dna.groupby("group").loss.agg(["mean","min","max"]).loc[classes]

def bounds(y, r, d, ratio, envelope):
    # For any DNA weights, attainable RNA imbalance spans the sum of
    # class-specific extrema. An inclusion of y requires this sum to span 0.
    lo = r["min" if envelope else "mean"].to_numpy()-y
    hi = r["max" if envelope else "mean"].to_numpy()-y
    constraints = [np.minimum(lo, ratio*lo), -np.maximum(hi, ratio*hi)]
    opts = dict(A_eq=[np.ones(len(r))], b_eq=[1], A_ub=constraints, b_ub=[0,0],bounds=(0,1))
    low = linprog(d["min" if envelope else "mean"], **opts)
    high = linprog(-d["max" if envelope else "mean"], **opts)
    if low.status==2 and high.status==2:
        return np.nan, np.nan
    assert low.success and high.success
    return low.fun, -high.fun

records = []
scenarios = [(key, frame.set_index("class").loc[classes], d) for key,frame in rna.groupby("series")]
late_dna = pd.read_table(root/"trajectory_tmem184b_sorted_score.tsv").groupby("cell").loss_protection.agg(["mean","min","max"])
late_rna = pd.read_table(root/"trajectory_tmem184b_sorted_rna.tsv")
late_rna["cell"] = late_rna.group.map({"baseline":"progenitor","comparison":"neuron"})
late_rna = late_rna.groupby("cell").usage.agg(["mean","min","max"]).loc[late_dna.index]
scenarios.append(("SRP102347",late_rna,late_dna))
fig, axes = plt.subplots(1,3,figsize=(11,4.2),sharey=True,layout="constrained")
for ax,(series,r,d) in zip(axes,scenarios):
    for ratio,envelope in [(1,False),(2,False),(2,True)]:
        for row in bulk.itertuples():
            low,high = bounds(row.inclusion,r,d,ratio,envelope)
            records.append([series,ratio,envelope,row.biosample,row.stage,row.inclusion,row.loss,low,high,low<=row.loss<=high])
    for ratio,envelope,color,label in [(2,True,"#dbe1e6","Observed endpoint ranges, 2-fold yield"),(2,False,"#97b6be","Class means, 2-fold yield"),(1,False,"#306778","Class means, equal yield")]:
        x = np.linspace(r["min" if envelope else "mean"].min(),r["max" if envelope else "mean"].max(),181)
        limits = np.array([bounds(y,r,d,ratio,envelope) for y in x])
        ax.fill_between(x,*limits.T,color=color,label=label)
        if ratio==1:
            ax.plot(x,limits[:,0],color=color,lw=0.8)
    for stage,group in bulk.groupby("stage"):
        ax.plot(group.inclusion,group.loss,color="0.35",lw=.8)
        ax.scatter(group.inclusion,group.loss,s=20,color="#9b431e")
        if stage in ("E13.5","E15.5","E16.5"):
            ax.annotate(stage.replace("E",""),(group.inclusion.mean(),group.loss.mean()),xytext=(2,4),textcoords="offset points",fontsize=7)
    ax.set(title=series,xlabel="Bulk cassette inclusion (%)",xlim=(-2,100),ylim=(5,103))
    ax.spines[["top","right"]].set_visible(False)
axes[0].set_ylabel("Protection at chr15:79342242 (%)")
axes[0].legend(loc="lower left",fontsize=7,frameon=False)
for ax,letter in zip(axes,"abc"):
    ax.text(0,1.02,letter,transform=ax.transAxes,fontweight="bold")
out=pd.DataFrame(records,columns=["series","max_yield_ratio","endpoint_ranges","biosample","stage","inclusion","protection","low","high","inside"])
out.to_csv(root/(stem+".tsv"),sep="\t",index=False)
for ext in ["pdf","svg"]:
    fig.savefig(root/(stem+"_figure."+ext))
print(out.groupby(["series","max_yield_ratio","endpoint_ranges"]).inside.agg(["sum","count"]))
print(out.query("endpoint_ranges and not inside")[["series","biosample","stage","protection","low","high"]])
