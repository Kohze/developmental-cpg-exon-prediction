"""Age-specific Dlk1 acceptor contrasts across developmental RNA series."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
data=pd.read_table(root/"fetal_external_tissue_contrasts.tsv")
plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(1,3,figsize=(7.1,3.55),sharey=True,layout="constrained")
for ax,study,letter in zip(axes,["ENCODE","SRP110806","ERP108893"],"abc"):
    group=data.query("study==@study")
    base=group.query("min_reads==1").set_index("age")
    deep=group.query("min_reads==20").dropna(subset=["difference"])
    ax.axvline(0,color=".65",ls=":",lw=.8)
    ax.hlines(base.index,base.min_pair,base.max_pair,color=".67",lw=1)
    ax.scatter(base.difference,base.index,s=23,facecolors="white",edgecolors="#23656b",zorder=3,label="All observed")
    ax.scatter(deep.difference,deep.age,s=12,color="#23656b",zorder=4,label="Depth-qualified")
    ax.set(title=f"{letter}   {study}",xlabel="Liver minus forebrain (pp)",xlim=(-40,62),xticks=[-30,0,30,60],
           yticks=np.arange(11.5,19),yticklabels=[f"E{x}.5" for x in range(11,19)],ylim=(19,11))
axes[0].legend(loc="lower left",frameon=False,fontsize=6)
for ext in ("pdf","svg"):
    fig.savefig(root/f"fetal_external_tissue_figure.{ext}")
