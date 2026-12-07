"""Display E14.5 cortical population counts and two-study local CpG specificity."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
dna=pd.read_table(root/"trajectory_tmem184b_e145_cortical_scores.tsv")
rna=pd.read_table(root/"trajectory_tmem184b_e145_cortical_rna.tsv")
gaps=pd.read_table(root/"trajectory_tmem184b_e145_cortical_two_study_gaps.tsv")
rlabels=["proliferating progenitor","differentiating progenitor","neuron"]
colors=["#307568","#b57332","#725284"]
fig=plt.figure(figsize=(7.1,5.6),layout="constrained")
grid=fig.add_gridspec(2,2,height_ratios=[1,1.05])
a,b,c=fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])
for j,cl in enumerate(["NSC","IPC","PN"]):
    group=dna[dna.group.eq(cl)].sort_values("rep")
    a.scatter(j+np.array([-.11,0,.11]),group.loss,color=colors[j],s=22)
    a.hlines(group.loss.mean(),j-.22,j+.22,color=colors[j],lw=1)
    for k,s in enumerate(["GSE51606","GSE65487"]):
        g=rna[(rna.series==s)&(rna.group==rlabels[j])]
        y=sum(50*g[side+"_inc"]/(g[side+"_inc"]+g[side+"_skip"]) for side in ("left","right"))
        b.scatter(j+[-.12,.12][k]+np.linspace(-.035,.035,len(y)),y,marker=['o','s'][k],s=20,
                  color=colors[j],facecolors='none' if k else colors[j],label=s if j==0 else None)
a.set(xticks=range(3),xticklabels=["NSC","IPC","PN"],ylim=(-5,104),ylabel="Loss-site protection (%)",title="a   E14.5 methylomes")
b.set(xticks=range(3),xticklabels=["Proliferating","Differentiating","Neuron"],ylim=(-5,104),ylabel="Exon inclusion (%)",title="b   E14.5 RNA libraries")
b.legend(frameon=False,fontsize=7)
c.scatter(gaps["E14.5"],gaps["E15.5"],s=13,color=".65",alpha=.7)
site=gaps[gaps.pos0.eq(79342242)]
c.scatter(site["E14.5"],site["E15.5"],s=30,color="#ac522a")
c.annotate("Candidate loss site",tuple(site[["E14.5","E15.5"]].iloc[0]),xytext=(-8,6),ha="right",textcoords="offset points",size=8)
c.axhline(0,color=".4",lw=.8);c.axvline(0,color=".4",lw=.8)
c.set(xlabel="Minimum progenitor minus maximum neuronal protection, E14.5 (points)",ylabel="E15.5 difference (points)",title="c   Local dyads covered in both cohorts")
for ax in [a,b,c]:ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/("trajectory_tmem184b_e145_cortical_figure."+ext))
