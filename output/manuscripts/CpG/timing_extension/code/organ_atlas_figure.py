"""Plot frozen predictive performance and coverage in the CD-1 organ atlas."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from benchmark_figures import BLUE, RUST, S, save


if __name__=="__main__":
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"pdf.fonttype":42,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False})
    stats=pd.read_table(S/"organ_atlas_transfer.tsv").set_index(["panel","comparison"])
    coverage=pd.read_table(S/"organ_atlas_contrasts.tsv")
    fig=plt.figure(figsize=(7.1,5.1),layout="constrained")
    grid=fig.add_gridspec(2,2,height_ratios=[1,1.35],width_ratios=[1,1.08])
    ax=fig.add_subplot(grid[0,:])
    pairs=["forebrain / liver","forebrain / hindbrain","hindbrain / liver"]
    table=pd.crosstab(coverage.pair,coverage.step).reindex(index=pairs,columns=range(1,7),fill_value=0)
    ax.imshow(table,cmap="Blues",aspect="auto",vmin=0,vmax=40)
    for i in range(len(pairs)):
        for j in range(6):
            v=table.iloc[i,j]
            ax.text(j,i,str(v) if v else "–",ha="center",va="center",color="white" if v>24 else "#283b44")
    ax.set_xticks(range(6),["11.5–12.5","12.5–13.5","13.5–14.5","14.5–15.5","15.5–16.5","16.5–P0"])
    ax.set_yticks(range(3),["Brain / liver","Brain / hindbrain","Hindbrain / liver"])
    ax.set_xlabel("Scoring interval (embryonic day to embryonic day or birth)")
    ax.set_title("a   Eligible exon contrasts by tissue pair and age",loc="left",weight="bold")
    for s in ax.spines.values():s.set_visible(False)
    a,b=fig.add_subplot(grid[1,0]),fig.add_subplot(grid[1,1])
    def point(axis,r,y,color):
        axis.plot([r.low,r.high],[y,y],color=color,lw=1.2)
        axis.plot(r.difference,y,"o",ms=4,color=color)
    for i,(name,compact) in enumerate([("separate minus reuse","Pairing"),("separate minus equal","RNA vs equal"),("CpG increment","Add CpG")]):
        point(a,stats.loc["all mapped",name],i-.09,BLUE)
        point(a,stats.loc["all mapped","disjoint ages, "+name],i+.09,RUST)
    a.set_yticks(range(3),["Pairing","RNA vs equal","Add CpG"])
    a.set_title("b   All 50 genes",loc="left",weight="bold")
    a.plot([],[],"o",color=BLUE,ms=4,label="All training ages")
    a.plot([],[],"o",color=RUST,ms=4,label="Disjoint ages")
    a.legend(loc="lower left",ncol=2,fontsize=7.1,frameon=False,borderaxespad=.2,
             handlelength=.7,columnspacing=.8)
    for i,pair in enumerate([*pairs,"no change in atlas dissection at target endpoints"]):
        point(b,stats.loc[pair,"separate minus reuse"],i,BLUE)
    b.set_yticks(range(4),["Brain / liver","Brain / hindbrain","Hindbrain / liver","Stable dissections"])
    b.set_title("c   Tissue and dissection sensitivity",loc="left",weight="bold")
    for ax in [a,b]:
        ax.axvline(0,color="#565e60",ls="--",lw=.8,zorder=0)
        ax.set_ylim(2.85,-.5);ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0)
        ax.set_xlabel("Difference in MAE (percentage points)")
    b.set_ylim(3.55,-.5)
    save(fig,"organ_atlas_transfer")
