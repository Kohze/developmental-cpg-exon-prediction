"""Compare the E13.5 two-site pattern with matched replicate ordering across stages."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
plt.rcParams.update({"svg.fonttype":"none","pdf.fonttype":42,"font.family":"Arial"})
root=Path(__file__).resolve().parent
stem="trajectory_tmem184b_score"
d=pd.read_table(root/(stem+"_matched_specimens.tsv")).query("stage=='E13.5'")
p=pd.read_table(root/(stem+"_within_pairs.tsv"))
w,=pd.read_table(root/"trajectory_tmem184b_paired_cutoffs.tsv").query("level=='stage means' and best_train").weight
fig=plt.figure(figsize=(7.2,5.8),layout="constrained")
grid=fig.add_gridspec(2,2,height_ratios=[1.35,1])
a,b=fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1])
c=fig.add_subplot(grid[1,:])
colors={"forebrain":"#ae592e","midbrain":"#137e75","hindbrain":"#76558e"}
xx=np.linspace(30,95,100);yy=np.linspace(25,85,100)
a.contour(xx,yy,w*xx[None,:]+(1-w)*(100-yy[:,None]),levels=[40,50,60,70],colors=".83",linewidths=.8)
for tissue,color in colors.items():
    g=d[d.tissue==tissue]
    a.scatter(g.gain,g.loss,label=tissue.capitalize(),color=color,s=36,edgecolors="white",linewidth=.4)
    for r in g.itertuples():
        offsets={"ENCBS793ZRY":(-8,7),"ENCBS725LVX":(8,-10)}
        offset=offsets.get(r.biosample,(2,6))
        a.annotate(f"{r.score:.1f}",(r.gain,r.loss),xytext=offset,textcoords="offset points",size=8,
                   ha="right" if offset[0]<0 else "left",
                   arrowprops={"arrowstyle":"-","lw":.5,"color":color} if r.biosample in offsets else None)
    q=p[p.tissue==tissue]
    order=np.sign(q.score)
    b.scatter(q.score.abs(),q.inclusion*order,color=color,s=24,alpha=.85)
a.set(xlim=(32,96),ylim=(30,84),xlabel="Gain-site protection (%)",ylabel="Loss-site protection (%)",title="a   E13.5 specimens")
a.legend(loc="upper right",frameon=False,fontsize=8)
b.axhline(0,color=".55",ls="--",lw=1)
b.set(xlabel="Within-pair score difference (points)",ylabel="Inclusion change in higher-score specimen\n(percentage points)",title="b   Matched tissue and stage")
for ax in (a,b):ax.spines[["top","right"]].set_visible(False)
sorted_dna=pd.read_table(root/"trajectory_tmem184b_sorted_score.tsv")
rna=pd.read_table(root/"trajectory_tmem184b_sorted_rna.tsv")
for j,(label,column) in enumerate([("Gain CpG","gain_protection"),("Loss CpG","loss_protection"),("CpG score","score"),("Exon inclusion","usage")]):
    for i,(cell,color) in enumerate([("progenitor","#52778b"),("neuron","#a95534")]):
        values=rna.loc[rna.group.eq("baseline" if i==0 else "comparison"),column] if column=="usage" else sorted_dna.loc[sorted_dna.cell.eq(cell),column]
        c.scatter(j+(i-.5)*.24+np.array([-.018,.018]),values,color=color,s=25,label=cell.capitalize() if j==0 else None)
c.set(xticks=range(4),xticklabels=["Gain CpG","Loss CpG","CpG score","RNA inclusion"],ylim=(-5,106),ylabel="Percent or score points",title="c   Sorted E15.5 cortex")
c.legend(loc="upper center",bbox_to_anchor=(.56,1.04),ncol=2,frameon=False,fontsize=8)
c.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/(stem+"_matched_figure."+ext))
