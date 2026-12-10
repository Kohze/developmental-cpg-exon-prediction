"""Plot measurement timing, paired gene errors and the gene-balanced benchmark."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "source_data"
BLUE, RUST, INK = "#006d77", "#9d432b", "#172d36"


def main():
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9,
                         "pdf.fonttype":42, "svg.fonttype":"none",
                         "axes.spines.right":False, "axes.spines.top":False})
    genes = pd.read_table(DATA / "gene_errors.tsv").sort_values("difference")
    estimates = pd.read_table(DATA / "frozen_model_errors.tsv")
    overall = estimates.iloc[0]
    fig = plt.figure(figsize=(7.1,5.15),layout="constrained")
    rows = fig.subfigures(3, 1, height_ratios=[1.15,1,1.08])
    time, paired, average = [row.subplots() for row in rows]
    def title(ax,label):
        ax.set_title(label,loc="left",weight="bold",fontsize=11,pad=6)
    title(time,"a   RNA and DNA are measured over different intervals")
    time.axis("off")
    time.set(xlim=(0,10),ylim=(-.25,3.35))
    for x,label in [(4.35,"Earlier age"),(6.75,"Shared age"),(9.15,"Later age")]:
        time.plot([x,x],[.05,2.52],color="#d6e0e1",lw=.8,zorder=0)
        time.text(x,2.71,label,ha="center",fontsize=8.5)
    for y,label,start,end,color in [(2.13,"Earlier RNA  ·  both models",4.35,6.75,BLUE),
                                    (1.22,"Local DNA  ·  added predictor",6.75,9.15,RUST),
                                    (.30,"Scoring RNA  ·  GSE100685",6.75,9.15,INK)]:
        time.text(.02,y,label,va="center",fontsize=9)
        time.plot([start,end],[y,y],color=color,lw=2.2,marker="o",ms=4)
    title(paired,f"b   Paired change in prediction error across {len(genes)} genes")
    index = np.arange(1,len(genes)+1)
    paired.axhline(0,color="#697b81",ls="--",lw=.8)
    paired.scatter(index,genes.difference,c=np.where(genes.difference < 0,BLUE,RUST),s=11,zorder=3)
    paired.set(xlabel="Genes ordered by paired change", ylabel="Change in MAE (pp)",
               xticks=[1,25,50,75,len(genes)], xlim=(-2,len(genes)+3))
    paired.text(.025,.90,"Lower error with CpG below zero",transform=paired.transAxes,fontsize=8)
    title(average,"c   Mean paired change and uncertainty")
    average.axvline(0,color="#697b81",ls="--",lw=.9)
    for i,row in estimates.iloc[:3].reset_index(drop=True).iterrows():
        color=INK if i==0 else BLUE
        average.plot([row.lower,row.upper],[i,i],lw=1.6,color=color)
        average.plot(row.difference,i,"D" if i==0 else "o",ms=5,color=color)
    average.set(yticks=[0,1,2], yticklabels=[f"All comparisons ({overall.genes} genes)",
                f"Brain only ({estimates.iloc[1].genes})",f"Brain–liver ({estimates.iloc[2].genes})"],
                ylim=(2.6,-.6),xlim=(-.153,.18),xticks=[-.1,-.05,0,.05,.1,.15],
                xlabel="MAE with local DNA minus MAE with earlier RNA alone (percentage points)")
    average.spines["left"].set_visible(False)
    average.tick_params(axis="y",length=0)
    for ext in ["pdf","svg"]:
        fig.savefig(ROOT / f"prediction_design.{ext}",bbox_inches="tight",pad_inches=.05)
    plt.close(fig)


if __name__ == "__main__":
    main()
