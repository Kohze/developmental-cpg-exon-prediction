"""Plot first-crossing uncertainty and the E13.5 neural tissue contrasts."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
root=Path(__file__).resolve().parent
s=pd.read_table(root/"trajectory_tmem184b_date_precision_means.tsv")
c=pd.read_table(root/"trajectory_tmem184b_date_precision_contrasts.tsv")
cutoff,=pd.read_table(root/"trajectory_exchange_tmem184b_threshold_specimens.tsv").cutoff.unique()
fig,axes=plt.subplots(2,3,figsize=(8,4.6),sharex=True,sharey=True,layout="constrained")
colors=["#675995","#0e796c","#ac5c2f"]
for row,series in enumerate(["ENCODE","GSE100685"]):
    for col,tissue in enumerate(["hindbrain","midbrain","forebrain"]):
        ax=axes[row,col]
        g=s[s.series.eq(series)&s.tissue.eq(tissue)]
        ax.axhline(cutoff,ls="--",color=".4",lw=.8)
        ax.fill_between(g.age.to_numpy(),100*g.lower.to_numpy(),100*g.upper.to_numpy(),color=colors[col],alpha=.16)
        ax.plot(g.age,100*g.estimate,color=colors[col],marker="o",ms=3)
        ax.set_title(f"{'abcdef'[3*row+col]}   {tissue.capitalize()}",loc="left",fontsize=10)
        if col==0:ax.set_ylabel(series+"\nInclusion (%)")
        if row==1:ax.set_xlabel("Embryonic day")
        ax.set(ylim=(0,100),xticks=[10.5,12.5,14.5,16.5])
        ax.spines[["right","top"]].set_visible(False)
for ext in ("svg","pdf"):
    fig.savefig(root/("trajectory_tmem184b_date_precision_figure."+ext))
