"""Common mixture fractions for two bulk CpGs and an optional splice constraint."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
stem = "trajectory_tmem184b_joint_composition"
bulk = pd.read_table(root/"trajectory_tmem184b_score_matched_specimens.tsv").query("tissue=='forebrain'").copy()
early = pd.read_table(root/"trajectory_tmem184b_e145_cortical_scores.tsv").rename(columns={"group":"cell"})
late = pd.read_table(root/"trajectory_tmem184b_sorted_score.tsv").rename(columns={"gain_protection":"gain","loss_protection":"loss"})
early_rna = pd.read_table(root/"trajectory_tmem184b_e145_cortical_rna_summary.tsv")
early_rna["cell"] = early_rna.group.map({"proliferating progenitor":"NSC","differentiating progenitor":"IPC","neuron":"PN"})
late_rna = pd.read_table(root/"trajectory_tmem184b_sorted_rna.tsv")
late_rna["cell"] = late_rna.group.map({"baseline":"progenitor","comparison":"neuron"})
refs = [(k,early,v.set_index("cell")) for k,v in early_rna.groupby("series")]
refs.append(("SRP102347",late,late_rna.groupby("cell").usage.agg(["min","max"])))

def distance(d, r, row, splice, sites=("gain","loss"), count_ranges=False):
    """Minimum common tolerance (points) for the gain and loss measurements."""
    n = len(d)
    low = d[list(sites)].to_numpy().T
    high = low
    if count_ranges:
        # Marginal Wilson score intervals; a sensitivity envelope, not a simultaneous band.
        nreads = d[[site+"_depth" for site in sites]].to_numpy().T
        z = 1.959963984540054
        p = low / 100
        center = (p+z*z/(2*nreads))/(1+z*z/nreads)
        half = z*np.sqrt(p*(1-p)/nreads+z*z/(4*nreads*nreads))/(1+z*z/nreads)
        low,high = 100*(center-half),100*(center+half)
    target = np.array([getattr(row,site) for site in sites])
    A = np.column_stack([np.vstack([low,-high]),-np.ones(2*len(sites))])
    b = np.r_[target,-target]
    if splice:
        endpoints = r.loc[d.cell]
        low = endpoints["min"].to_numpy()-row.inclusion
        high = endpoints["max"].to_numpy()-row.inclusion
        # A class may contribute between one and two units of informative RNA per DNA unit.
        A = np.vstack([A,np.r_[np.minimum(low,2*low),0],np.r_[-np.maximum(high,2*high),0]])
        b = np.r_[b,0,0]
    fit = linprog(np.r_[np.zeros(n),1],A_ub=A,b_ub=b,A_eq=[np.r_[np.ones(n),0]],b_eq=[1],bounds=(0,None))
    if fit.status==2:
        return np.nan
    assert fit.success
    return fit.fun

records = []
for k,d,r in refs:
    for depth in (1,5):
        original = d.loc[(d.gain_depth>=depth)&(d.loss_depth>=depth)]
        for paired in (True,False):
            endpoints = original[["cell","gain","loss"]] if paired else original[["cell","gain"]].merge(original[["cell","loss"]],on="cell")
            for row in bulk.itertuples():
                for splice in (False,True):
                    if splice and pd.isna(row.inclusion):
                        continue
                    error = distance(endpoints,r,row,splice)
                    records.append((k,depth,len(original),paired,splice,row.stage,row.biosample,row.gain,row.loss,row.inclusion,error))
out = pd.DataFrame(records,columns=["rna_series","min_depth","n_dna_references","paired_sites","require_inclusion","stage","biosample","gain","loss","inclusion","minimum_tolerance"])
out.to_csv(root/(stem+".tsv"),sep="\t",index=False)
checks=[]
for k,d,r in refs:
    d=d.query("gain_depth>=5 and loss_depth>=5")
    for row in bulk.dropna(subset=["inclusion"]).itertuples():
        for sites,intervals in [(("loss",),False),(("gain","loss"),False),(("gain","loss"),True)]:
            error=distance(d,r,row,True,sites,intervals)
            checks.append([k,row.biosample,"+".join(sites),intervals,error])
sensitivity=pd.DataFrame(checks,columns=["rna_series","biosample","sites","reference_count_ranges","minimum_tolerance"])
sensitivity.to_csv(root/(stem+"_sensitivity.tsv"),sep="\t",index=False)
print(sensitivity.assign(exact=sensitivity.minimum_tolerance<1e-8).groupby(["rna_series","sites","reference_count_ranges"]).exact.sum())
fig,axes=plt.subplots(2,2,figsize=(8,6.6),layout="constrained")
axes=axes.ravel()
colors={"NSC":"#84416c","IPC":"#9d661c","PN":"#1c766f","progenitor":"#84416c","neuron":"#1c766f"}
for ax,d,title in zip(axes[:2],[early,late],["E14.5 cortical DNA","E15.5 cortical DNA"]):
    for depth,color in [(1,"#e0e4e6"),(5,"#b6d4d1")]:
        ref=d.query("gain_depth>=@depth and loss_depth>=@depth")
        xy=ref[["gain","loss"]].to_numpy()
        poly=xy[ConvexHull(xy).vertices]
        ax.fill(*poly.T,color=color,alpha=.9)
    for cell,g in d.groupby("cell"):
        ax.scatter(g.gain,g.loss,c=colors[cell],marker="s",s=20,label=cell,zorder=3)
    ax.scatter(bulk.gain,bulk.loss,facecolor="none",edgecolor="#292929",s=27,label="Forebrain")
    ax.set(title=title,xlabel="Gain-site protection (%)",xlim=(-4,104),ylim=(0,105))
    ax.legend(fontsize=7,frameon=False,loc="lower right")
axes[0].set_ylabel("Loss-site protection (%)")
ax=axes[2]
subset=out.query("min_depth==5 and paired_sites and require_inclusion")
for k,marker,col in zip(subset.rna_series.unique(),["o","x","s"],["#287e78","#913c55","#785f2c"]):
    g=subset.query("rna_series==@k").sort_values(["stage","biosample"])
    x=np.arange(len(g))
    ax.scatter(x,g.minimum_tolerance,marker=marker,label=k,s=19,color=col)
    for i in np.flatnonzero(g.minimum_tolerance.isna()):
        ax.plot(i,-2,marker="v",color=col,ms=5)
ax.set(title="Joint DNA and RNA fit",ylabel="Minimum DNA tolerance (points)",xlabel="Forebrain stage (embryonic day)",xticks=np.arange(0.5,12,2),xticklabels=["10.5","11.5","12.5","13.5","15.5","16.5"])
ax.legend(fontsize=7,frameon=False)
ax=axes[3]
for k,marker,col,shift in zip(subset.rna_series.unique(),["o","x","s"],["#287e78","#913c55","#785f2c"],[-.06,0,.06]):
    g=sensitivity.query("rna_series==@k")
    counts=[int((v.minimum_tolerance<1e-8).sum()) for v in
            [g[g.sites.eq("loss")],g[g.sites.eq("gain+loss") & ~g.reference_count_ranges],g[g.reference_count_ranges]]]
    ax.plot(np.arange(3)+shift,counts,color=col,marker=marker,lw=1,label=k)
ax.set(title="Sensitivity to endpoint precision",ylabel="Specimens compatible (of 12)",yticks=[0,3,6,9,12],ylim=(0,12.6),xticks=[0,1,2],xticklabels=["Loss only","Two sites","Two sites with\ncount intervals"])
for ax,letter in zip(axes,"abcd"):
    ax.text(0,1.02,letter,transform=ax.transAxes,fontweight="bold")
    ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):
    fig.savefig(root/(stem+"_figure."+ext))
print(subset.groupby("rna_series").minimum_tolerance.agg(["count",lambda x:(x<=1e-8).sum(),lambda x:(x<=5).sum(),"max"]))
