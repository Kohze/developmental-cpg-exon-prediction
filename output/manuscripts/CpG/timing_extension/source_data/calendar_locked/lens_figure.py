"""Plot frozen fetal CpG predictions against independently measured lens RNA."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SOURCE = Path(__file__).resolve().parent
BLUE, ORANGE, GRAY = "#155c7e", "#a24a29", "#63727a"


def main(output):
    observed = pd.read_table(SOURCE / "lens_gene_predictions.tsv")
    reference = observed.loc[observed.dna_measure == "ref_c"]
    comparisons = pd.read_table(SOURCE / "lens_comparisons.tsv").query("uncertainty == 'refit'")
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":8, "pdf.fonttype":42,
                         "svg.fonttype":"none", "axes.linewidth":0.65})
    fig = plt.figure(figsize=(7.10, 3.2))
    ax = fig.add_axes([.095,.24,.31,.56])
    forest = fig.add_axes([.72,.24,.255,.56])
    ax.scatter(reference.target, reference.local, s=12, c=BLUE, alpha=.72, linewidths=0)
    ax.axhline(0,color=GRAY,lw=.6)
    ax.axvline(0,color=GRAY,lw=.6)
    ax.plot([-20,12],[-20,12],color=GRAY,lw=.85,ls="--")
    ax.set(xlim=(-20,12),ylim=(-60,40),xticks=[-20,-10,0,10],yticks=[-60,-40,-20,0,20,40],
           xlabel="Measured RNA contrast (points)",ylabel="Local DNA estimate (points)")
    rows=[("local","equal","Local vs equal"),
          ("distant","equal","Distant vs equal"),
          ("local","distant","Local vs distant"),
          ("local_shrunk","equal","Fitted local vs equal")]
    for mode,dy,color,symbol in [("ref_c",-.14,BLUE,"o"),("dyad",.14,ORANGE,"s")]:
        panel=comparisons.loc[comparisons.DNA==mode].set_index(["rule","comparator"])
        for i,(rule,comparator,label) in enumerate(rows):
            point=panel.loc[(rule,comparator)]
            forest.plot([point.low,point.high],[i+dy,i+dy],color=color,lw=1.15)
            forest.plot(point.delta,i+dy,marker=symbol,color=color,ms=4.0)
    forest.axvline(0,color=GRAY,lw=.8,ls="--")
    forest.set(ylim=(3.6,-.6),yticks=np.arange(4),yticklabels=[r[2] for r in rows],
               xlim=(-4.2,11),xticks=[-4,0,4,8],xlabel="Difference in MAE (points)")
    forest.tick_params(axis="y",length=0,pad=3,labelsize=7.6)
    forest.spines["left"].set_visible(False)
    for a in (ax,forest):
        a.spines[["top","right"]].set_visible(False)
    fig.text(.017,.93,"a",fontsize=12,weight="bold")
    fig.text(.055,.93,"Lens fiber minus epithelium",fontsize=9.4,weight="bold")
    fig.text(.055,.85,"E14.5 to P0.5 · 38 genes",color=GRAY)
    fig.text(.465,.93,"b",fontsize=12,weight="bold")
    fig.text(.503,.93,"Paired changes in prediction error",fontsize=9.4,weight="bold")
    fig.text(.503,.85,"Positive values favor the comparator",color=GRAY)
    refs=[plt.Line2D([0],[0],ls="",marker=m,color=c,ms=4.5,label=l) for m,c,l in
          [("o",BLUE,"Reference C (38 genes)"),("s",ORANGE,"Dyad (43 genes)")]]
    fig.legend(handles=refs,loc="lower center",bbox_to_anchor=(.72,.005),frameon=False,
               ncol=2,fontsize=7.5,handletextpad=.1,columnspacing=.8)
    for suffix in ["pdf","svg"]:
        fig.savefig(output / ("lens_transfer."+suffix))
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,default=SOURCE.parents[1])
    main(parser.parse_args().out)
