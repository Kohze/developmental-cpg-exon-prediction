"""Draw the external specimen-pairing and calendar-locked prediction results."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
BLUE="#176282"; ORANGE="#ab5528"; GREY="#586775"; INK="#243642"

def main(folder):
    pair=pd.read_table(OUT/"atlas_tissue_overlap_audit.tsv").set_index("design")
    forecast=pd.read_table(OUT/"calendar_scores.tsv").query("training=='past' and panel=='stable'")
    refit=pd.read_table(OUT/"calendar_refits.tsv")
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.4,"axes.labelsize":8,
                         "pdf.fonttype":42,"svg.fonttype":"none","axes.linewidth":.6,"text.color":INK})
    fig,ax=plt.subplots(1,2,figsize=(7.1,3.55),gridspec_kw={"width_ratios":[1.02,1.08]})
    fig.subplots_adjust(left=.18,right=.985,top=.76,bottom=.22,wspace=.75)
    labels=["Both reused","Liver reused","Brain reused","Independent","Both distinct","Equal changes"]
    keys=["both reused","liver reused","brain reused","independent","both distinct"]
    val=[*pair.loc[keys,"mae"],pair.equal_mae.iloc[0]]
    for i,err in enumerate(val):
        ax[0].plot(err,i,"o",ms=6,color=GREY if i!=4 else BLUE)
    ax[0].axvline(val[-1],lw=.8,ls="--",color=GREY,alpha=.7)
    ax[0].set(yticks=np.arange(6),yticklabels=labels,ylim=(5.65,-.65),xlim=(1.68,3.03),xticks=[1.8,2.2,2.6,3])
    for timing,dy,c,marker,label in [("lag",-.14,BLUE,"o","Earlier DNA"),("current",.14,ORANGE,"s","Target-interval DNA")]:
        r=forecast[forecast.timing==timing].set_index("rule")
        for i,k in enumerate(["unscaled","equal","local","distant","rna"]):
            ax[1].plot(r.at[k,"mae"],i+dy,marker=marker,ms=5.1,color=c,linestyle="none",label=label if i==0 else None)
    ax[1].set(yticks=np.arange(5),yticklabels=["Unscaled RNA","Equal changes","RNA + local","RNA + distant","Fitted RNA"],
              ylim=(4.65,-.65),xlim=(6.15,7.27),xticks=[6.2,6.6,7,7.2])
    for a in ax:
        a.spines[["top","right","left"]].set_visible(False)
        a.grid(axis="x",lw=.4,color="#c3cdd1")
        a.set_axisbelow(True)
        a.tick_params(axis="y",length=0,pad=3,labelsize=8)
        a.set_xlabel("Mean absolute error (points)")
    fig.text(.017,.93,"a",fontsize=13,weight="bold")
    fig.text(.050,.93,"Four-specimen atlas training",fontsize=9.6,weight="bold")
    fig.text(.510,.93,"b",fontsize=13,weight="bold")
    fig.text(.545,.93,"Early fetal CpG nomination",fontsize=9.6,weight="bold")
    fig.text(.050,.858,"5,112 contrasts · 1,771 genes",fontsize=8,color=GREY)
    fig.text(.545,.858,"223 or 228 stable atlas contrasts",fontsize=8,color=GREY)
    ax[1].legend(loc="upper center",bbox_to_anchor=(.29,-.25),ncol=2,frameon=False,fontsize=7.7,
                 handletextpad=.1,columnspacing=.7)
    for ext in ["pdf","svg"]:
        fig.savefig(folder/("calendar_locked_transfer."+ext))
    plt.close(fig)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--out",type=Path,default=OUT)
    main(ap.parse_args().out)
