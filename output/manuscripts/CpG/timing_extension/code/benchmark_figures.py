"""Vector figures for the developmental tissue-contrast prediction benchmark."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT=Path(__file__).resolve().parents[1]
S=ROOT/"source_data"
INK,BLUE,RUST,GREY="#183442","#006c78","#a24928","#819197"


def title(ax,s):
    ax.set_title(s,loc="left",weight="bold",fontsize=10,pad=7)


def save(fig,name):
    for extension in ["svg","pdf"]:
        fig.savefig(ROOT/f"{name}.{extension}",bbox_inches="tight",pad_inches=.05)
    plt.close(fig)


def benchmark():
    rules=pd.read_table(S/"benchmark_rules.tsv").set_index("rule")
    genes=pd.read_table(S/"benchmark_genes.tsv")
    fig=plt.figure(figsize=(7.1,4.7),layout="constrained")
    top,bottom=fig.subfigures(2,1,height_ratios=[1,1.3])
    time=top.subplots(); title(time,"a   What is available when the tissue contrast is scored?")
    time.set(xlim=(0,10),ylim=(-.4,2.95)); time.axis("off")
    for x,label in [(4.5,"Earlier age"),(6.9,"Shared age"),(9.25,"Final age")]:
        time.text(x,2.57,label,ha="center",fontsize=8.5)
        time.plot([x,x],[-.05,2.35],color="#dae3e5",zorder=0,lw=.8)
    for y,label,l,r,col in [(1.96,"Earlier RNA  ·  predictor",4.5,6.9,BLUE),
                            (1.13,"Local CpG  ·  added predictor",6.9,9.25,RUST),
                            (.30,"Separate RNA series  ·  outcome",6.9,9.25,INK)]:
        time.text(0,y,label,va="center")
        time.plot([l,r],[y,y],marker="o",ms=4,color=col,lw=2)
    left,right=bottom.subplots(1,2,gridspec_kw={"width_ratios":[1.25,1]})
    title(left,"b   Average prediction error")
    names=["unscaled","zero","combined","rna"]
    labels=["Carry RNA forward","Equal tissue changes","Earlier RNA + CpG","Fitted earlier RNA"]
    for i,name in enumerate(names):
        x=rules.loc[name,"mae"]; col={"combined":RUST,"rna":BLUE}.get(name,GREY)
        left.plot(x,i,"o",color=col,ms=5);left.text(x+.055,i,f"{x:.3f}",va="center",fontsize=8)
    left.axvline(rules.loc["zero","mae"],color=GREY,ls=":",lw=1,zorder=0)
    left.set(yticks=range(4),yticklabels=labels,ylim=(3.6,-.6),xlim=(7.06,8.52),xticks=[7.2,7.6,8.0,8.4],
             xlabel="Mean absolute error (pp)")
    left.tick_params(axis="y",length=0);left.spines["left"].set_visible(False)
    title(right,"c   Adding CpG, gene by gene")
    delta=np.sort(genes.combined-genes.rna)
    right.scatter(np.arange(1,len(delta)+1),delta,c=np.where(delta<0,BLUE,RUST),s=11)
    right.axhline(0,color=GREY,ls=":",lw=.9,zorder=0)
    right.set(xlim=(-2,100),xticks=[1,50,97],xlabel="Genes ordered by change",ylabel="Change in error (pp)")
    save(fig,"rna_benchmark")


def shared_age():
    fits=pd.read_table(S/"shared_age_weights.tsv").query('rule=="rna"')
    scores=pd.read_table(S/"shared_age_scores.tsv")
    control_weights=pd.read_table(S/"independent_middle_weights.tsv").query('fold=="all" and design=="independent"')
    control_scores=pd.read_table(S/"independent_middle_scores.tsv").query('fold=="all" and design=="independent"')
    fits=pd.concat([fits,control_weights.rename(columns={"weight":"rna"})],ignore_index=True)
    scores=pd.concat([scores,control_scores.rename(columns={"mae":"rna"})],ignore_index=True)
    fig=plt.figure(figsize=(7.1,3.8),layout="constrained")
    top,bottom=fig.subfigures(2,1,height_ratios=[.85,1.15])
    ax=top.subplots();title(ax,"a   Pairing specimens at the shared age")
    ax.set(xlim=(0,10),ylim=(-.1,3.4));ax.axis("off")
    for x,s in [(4.1,"Earlier age"),(6.25,"Shared age"),(8.7,"Final age")]:
        ax.text(x,2.94,s,ha="center",weight="bold",fontsize=8.5)
    for y,tag,middle in [(2.19,"Reuse specimen","A   |   A"),(1.48,"Use the other specimen","A   |   B"),
                         (.77,"Choose independently","A   |   A or B")]:
        ax.text(0,y,tag,va="center")
        for x,s in [(4.1,"Mean"),(6.25,middle),(8.7,"Mean")]:
            ax.text(x,y,s,ha="center",va="center",color=RUST if x==6.25 else INK)
        ax.annotate("",xy=(5.38,y),xytext=(4.49,y),arrowprops={"arrowstyle":"->","color":BLUE})
        ax.annotate("",xy=(8.32,y),xytext=(7.12,y),arrowprops={"arrowstyle":"->","color":INK})
    ax.text(0,.05,"Illustration for one tissue starting with specimen A. The fit also uses choices starting with B.",fontsize=8)
    a,b=bottom.subplots(1,2,gridspec_kw={"width_ratios":[1,1]})
    names=["same","mean","independent","different"]
    for plot,label,xlabel in [(a,"b   Weight on earlier RNA","Fitted weight"),(b,"c   Error in the other RNA series","Mean absolute error (pp)")]:
        title(plot,label)
        plot.set(yticks=range(4),yticklabels=["Reuse","Two-specimen mean","Independent choice","Other specimen"] if plot==a else [],
                 xlabel=xlabel,ylim=(3.65,-.65))
        plot.tick_params(axis="y",length=0)
        plot.spines["left"].set_visible(False)
        for i,series in enumerate(["ENCODE","GSE100685"]):
            col,marker,shift=[(BLUE,"o",-.14),(RUST,"s",.14)][i]
            for j,name in enumerate(names):
                group=fits[(fits.training==series)&(fits.design==name)]
                if plot==a:
                    plot.plot([group.rna.min(),group.rna.max()],[j+shift]*2,color=col,lw=1.5)
                    value=group.rna.median()
                else:
                    value=scores.loc[(scores.training==series)&(scores.design==name),"rna"].item()
                plot.plot(value,j+shift,marker,color=col,ms=4.5,label=series+" training" if j==0 else None)
    a.axvline(0,color=GREY,ls=":",lw=.8);a.set_xlim(-.36,.51)
    b.set(xlim=(6.97,8.63),xticks=[7.0,7.5,8,8.5])
    b.legend(loc="upper center",bbox_to_anchor=(.5,-.29),ncol=2,frameon=False,fontsize=7.5,
             handlelength=1, columnspacing=.7)
    save(fig,"shared_age_training")


def stress():
    tab=pd.read_table(S/"benchmark_refit_intervals.tsv").set_index(["training","design","comparison"])
    fig,axes=plt.subplots(1,3,figsize=(7.1,2.72),layout="constrained",sharey=True)
    fields=[("RNA difference","different vs same","a   Other vs reuse"),("RNA minus zero","different","b   RNA vs zero"),
            ("combined minus RNA","different","c   Added CpG")]
    for ax,(contrast,design,label) in zip(axes,fields):
        title(ax,label)
        ax.axvline(0,ls=":",color=GREY,lw=1)
        for i,series in enumerate(["ENCODE","GSE100685"]):
            for j,scope in enumerate([design,"disjoint ages"]):
                row=tab.loc[(series,scope,contrast)]
                y=i*2+j
                col=BLUE if j==0 else RUST
                ax.plot([row.low,row.high],[y,y],lw=1.4,color=col)
                ax.plot(row.estimate,y,["o","s"][j],ms=4.5,color=col)
        ax.set_ylim(3.55,-.55); ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0)
    axes[0].set_yticks(range(4),["ENCODE · all dates","ENCODE · disjoint","GSE100685 · all dates","GSE100685 · disjoint"])
    for ax in axes: ax.set_xlabel("Difference in MAE (pp)")
    save(fig,"calendar_transfer")


if __name__=="__main__":
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.5,"pdf.fonttype":42,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.6})
    benchmark(); shared_age(); stress()
