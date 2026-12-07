"""Reproduce the two validation panels from the tabulated out-of-sample errors."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from all_switches_rna_catalogue import ROOT,DEST

def main():
    fig,ax=plt.subplots(1,2,figsize=(10.8,4.0),layout="constrained",gridspec_kw={"width_ratios":[1.25,1]})
    r=[]
    for label,suffix in [("Original controls",""),("Depth-matched controls","_depth_matched")]:
        data=pd.read_table(DEST/f"cpg_external_12_13_summary{suffix}.tsv").query("subset=='all'")
        for cls in ["all","single","same_direction","opposite_directions"]:
            row=data[data.feature.eq(cls)].iloc[0]
            r.append((label,cls,row.local_minus_control,row.lo,row.hi))
    for i,(label,color) in enumerate([("Original controls","#087E82"),("Depth-matched controls","#965012")]):
        v=[x for x in r if x[0]==label]
        y=np.arange(4)[::-1]+(0.10 if i==0 else -0.10)
        p,lo,hi=np.asarray([x[2:] for x in v]).T
        ax[0].errorbar(p,y,xerr=[p-lo,hi-p],fmt="o",capsize=3,color=color,label=label)
    ax[0].axvline(0,color="0.5",lw=.8)
    ax[0].set(yticks=[3,2,1,0],yticklabels=["All features","Single CpG","Same-direction triplet","Mixed-direction triplet"],
              xlabel="Local minus control prediction error (pp)",title="A   Transfer to separate RNA libraries")
    ax[0].legend(loc="upper left",bbox_to_anchor=(0,-.18),frameon=False,fontsize=9)
    z=pd.read_table(DEST/"frmd4a_prediction_summary.tsv").query("subset=='all' and endpoint=='psi'")
    models=["age_state","control","both"]
    for i,(unit,color) in enumerate([("age","#087E82"),("tissue","#965012")]):
        v=z[z.unit.eq(unit)].set_index("model").loc[models]
        ax[1].plot(np.arange(3),v.fold_mean_MAE,marker="o",color=color,label="Held-out "+("age" if i==0 else "region"))
    ax[1].set(xticks=range(3),xticklabels=["Age +\nmarkers","Add control\nCpG","Add control\nand local CpGs"],
              ylabel="Mean absolute error (pp)",title="B   Frmd4a exon inclusion")
    ax[1].legend(loc="upper left",bbox_to_anchor=(0,-.18),frameon=False,fontsize=9)
    for a in ax:
        a.spines[["top","right"]].set_visible(False)
        a.grid(axis="x" if a==ax[0] else "y",alpha=.12)
        a.title.set_fontsize(11)
    fig.savefig(ROOT/"output/Developmental_CpG_prediction_validation.png",dpi=220,bbox_inches="tight")

if __name__=="__main__":main()
