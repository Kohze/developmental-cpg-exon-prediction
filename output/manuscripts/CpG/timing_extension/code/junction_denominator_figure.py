"""Plot paired sensitivity estimates and conditional gene-bootstrap intervals."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from benchmark_figures import BLUE, RUST, S, save


if __name__ == "__main__":
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"pdf.fonttype":42,
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    data=pd.read_table(S/"junction_denominator_genes.tsv")
    fig,axes=plt.subplots(1,2,figsize=(7.15,3.55),sharey=True)
    fig.subplots_adjust(left=.30,right=.97,top=.76,bottom=.18,wspace=.24)
    labels=[]
    row=0
    results=[]
    for panel in ["matched","omit E14.5"]:
        for rule in ["all anchor","direct routes"]:
            for train,color,marker in [("ENCODE",BLUE,"o"),("GSE100685",RUST,"s")]:
                part=data.loc[(data.panel==panel)&(data.definition==rule)&(data.training==train)].sort_values("gene")
                draws=np.random.default_rng(20261209).integers(len(part),size=(10000,len(part)))
                y=row+(-.13 if train=="ENCODE" else .13)
                for ax,metric,diff in zip(axes,["pairing","cpg"],
                            [part.different_rna-part.same_rna,part.different_combined-part.different_rna]):
                    point=diff.mean()
                    lo,hi=np.quantile(diff.to_numpy()[draws].mean(axis=1),[.025,.975])
                    ax.plot([lo,hi],[y,y],color=color,lw=1.2)
                    ax.plot(point,y,color=color,marker=marker,ms=4.2,ls="",label=train)
                    results.append([panel,rule,train,metric,len(part),point,lo,hi])
            labels.append(("All ages" if panel=="matched" else "Omit E14.5")+" · "+rule)
            row+=1
    for ax,title in zip(axes,["a   Separate minus reused RNA","b   RNA + CpG minus RNA"]):
        ax.set_title(title,loc="left",weight="bold",fontsize=9)
        ax.set_ylim(3.55,-.55)
        ax.axvline(0,color="#4b5255",ls="--",lw=.8,zorder=0)
        ax.axhline(1.5,color="#c7cdd0",lw=.65,zorder=0)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y",length=0)
        ax.set_xlabel("Difference in MAE (percentage points)")
    axes[0].set_yticks(range(4),labels)
    handles,names=axes[0].get_legend_handles_labels()
    fig.legend(handles[:2],["ENCODE training","GSE100685 training"],loc="upper center",ncol=2,frameon=False)
    pd.DataFrame(results,columns=["panel","definition","training","effect","genes","estimate","low","high"]).to_csv(
        S/"junction_denominator_intervals.tsv",sep="\t",index=False)
    save(fig,"junction_denominator")
