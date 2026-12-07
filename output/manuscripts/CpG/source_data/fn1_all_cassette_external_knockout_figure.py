"""Independent knockout contrasts and the Nap1l4 junctions in both experiments."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
src=root if (root/"prc2_SRP117246_manifest.tsv").exists() else root.parent
scores=pd.read_table(root/"fn1_all_cassette_external_knockout_scores.tsv").query("study=='SRP187461' and eligible").sort_values("rank")
folds=pd.read_table(root/"fn1_all_cassette_distance_holdouts.tsv")
candidates=folds.query("rank<=2").event.unique()
event,=folds.query("gene=='Nap1l4'").event.unique()
original=pd.read_table(root/"fn1_all_cassette_counts.tsv.gz").query("event==@event").merge(pd.read_table(src/"prc2_SRP117246_manifest.tsv")[["sample_acc","group"]],on="sample_acc")
external=pd.read_table(root/"fn1_all_cassette_external_panel.tsv.gz").query("study=='SRP187461' and event==@event")
plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(2,2,figsize=(7.1,5.9),layout="constrained")
a,b=axes[0]
a.plot(scores["rank"],scores.weaker,color=".55",lw=1)
a.axhline(0,color=".65",ls=":",lw=.8)
for r in scores[scores.event.isin(candidates)].itertuples():
    a.scatter(r.rank,r.weaker,color="#176b70",s=18)
    a.annotate(r.gene,(r.rank,r.weaker),xytext=(-26,7) if r.gene=="Clstn1" else (5,4),textcoords="offset points")
a.set(xscale="log",xticks=[1,10,100,590],xticklabels=[1,10,100,590],xlabel="Rank among 590 covered exons",ylabel="Weaker oriented Suz12 knockout change (pp)")
a.set_title("a   Independent PRC2 subunit loss",loc="left",fontweight="bold",fontsize=9)
for i,(table,group) in enumerate([(original,"WT"),(original,"EzhDKO"),(original,"addback"),(external,"WT"),(external,"Suz12KO")]):
    z=table[table.group.eq(group)].sort_values("sample_acc")
    x=np.arange(len(z))*.06+i-.06
    for side,offset,marker,color in [("left",-.1,"o","#176b70"),("right",.1,"^","#a54b27")]:
        values=100*z[side+"_inc"]/z[side+"_total"]
        b.scatter(x+offset,values,marker=marker,s=13,color=color,label=side.capitalize() if i==0 else None)
        b.hlines(values.mean(),i+offset-.09,i+offset+.09,color=color,lw=1)
b.axvline(2.5,color=".65",ls=":",lw=.8)
b.set(xticks=range(5),xticklabels=["WT","Double KO","Addback","WT","Suz12 KO"],ylabel="Nap1l4 junction inclusion (%)",xlabel="SRP117246                         SRP187461")
b.tick_params(axis="x",rotation=25)
b.legend(frameon=False,fontsize=7)
b.set_title("b   Nap1l4 at both splice boundaries",loc="left",fontweight="bold",fontsize=9)
c,d=axes[1]
groups=["Suz12KO","P213KO","P213JKO","P213JAKO","P213JAEKO","P213EKO","JAKO"]
labels=["Suz12","Pcl1-3","Pcl1-3 + J","Pcl1-3 + JA","Pcl1-3 + JAE","Pcl1-3 + E","JA"]
for axis,reference,selected,display in [(c,"WT",groups,labels),(d,"P213KO",["P213JKO","P213EKO"],["+ Jarid2","+ Epop"])]:
    for i,(side,offset,color,marker) in enumerate([("left",-.1,"#176b70","o"),("right",.1,"#a54b27","^")]):
        values=100*external[side+"_inc"]/external[side+"_total"]
        baseline=values[external.group.eq(reference)].to_numpy()
        for j,g in enumerate(selected):
            pairings=values[external.group.eq(g)].to_numpy()[:,None]-baseline
            axis.hlines(j+offset,pairings.min(),pairings.max(),color=color,lw=.8)
            axis.scatter(pairings.mean(),j+offset,color=color,marker=marker,s=16)
    axis.axvline(0,color=".6",ls=":",lw=.8)
    axis.set(yticks=range(len(display)),yticklabels=display,ylim=(len(display)-.4,-.6),xlabel="Inclusion difference (percentage points)")
c.set_title("c   Deletion lines versus wild type",loc="left",fontweight="bold",fontsize=9)
d.set_title("d   Additional deletion on Pcl1-3 background",loc="left",fontweight="bold",fontsize=8)
for ext in ("pdf","svg"):
    fig.savefig(root/f"fn1_all_cassette_external_knockout_figure.{ext}")

