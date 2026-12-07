"""Compare prior-interval RNA and local CpG predictors on common support."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({"svg.fonttype":"none","pdf.fonttype":42,"font.family":"Arial"})
root=Path(__file__).resolve().parent
scores=pd.read_table(root/"trajectory_prior_rna_summary.tsv").set_index("model")
rows=pd.read_table(root/"trajectory_prior_rna_rows.tsv.gz")
fig=plt.figure(figsize=(8,5.8),layout="constrained")
grid=fig.add_gridspec(2,2,height_ratios=[1,.72])
a,b,c,d=fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,0]),fig.add_subplot(grid[1,1])
for i,(pair,sign) in enumerate([("hindbrain / liver",-1),("liver / midbrain",1)]):
    v=rows[(rows.gene=="Dync1i2")&(rows.fid==165)&(rows.step==2)&(rows.pair==pair)].iloc[0]
    for j,(key,label,color,m) in enumerate([("observed_ext","External RNA","#202329","o"),("prior","Preceding RNA","#ad582f","^"),("local_pred_enc","Local CpG","#167477","s")]):
        a.scatter(i+(j-1)*.12,sign*v[key],color=color,marker=m,label=label if i==0 else None)
a.set(xticks=[0,1],xticklabels=["Hindbrain","Midbrain"],ylim=(0,30),ylabel="Inclusion change above liver (pp)")
a.legend(frameon=False,fontsize=8)
a.set_title("a   Dync1i2, E12.5 to E13.5",loc="left",fontsize=10)
for i,(key,label) in enumerate([("equal","Equal tissue changes"),("prior","Preceding RNA"),("local_pred_enc","Local CpG"),("control_pred_enc","Distant CpG"),("blend","Half RNA + half local"),("control_blend","Half RNA + half distant")]):
    v=scores.loc[key]
    b.plot([v.lower_half,v.upper_half],[i,i],color=".45")
    b.scatter(v.difference_from_half_prior,i,color="#167477")
    b.text(-.06,i,label,transform=b.get_yaxis_transform(),ha="right",va="center",fontsize=8)
b.axvline(0,color=".6",ls=":",lw=.8)
b.set(yticks=[],xlabel="Excess error over half\npreceding RNA (pp)",ylim=(5.6,-.6))
b.set_title("b   654 contrasts in 97 genes",loc="left",fontsize=10)
weights=pd.read_table(root/"trajectory_prior_rna_weights.tsv")
for i,(training,label) in enumerate([("observed_enc","ENCODE"),("observed_ext","GSE100685")]):
    fold=weights[weights.training==training].groupby("model").heldout_mae.mean()
    for j,(model,color,marker) in enumerate([("prior only","#44444a","o"),("prior + local","#167477","s"),("prior + distant","#ad582f","^")]):
        v=fold[model]
        c.scatter(v,i+(j-1)*.19,marker=marker,color=color,label=model if i==0 else None)
        c.annotate(f"{v:.2f}",(v,i+(j-1)*.19),xytext=(5,0),textcoords="offset points",va="center",fontsize=8)
c.set(yticks=[0,1],yticklabels=["ENCODE","GSE100685"],ylim=(-.45,1.45),xlim=(7.04,7.42),ylabel="Training RNA series",xlabel="Held-out GSE100685\nmean absolute error (pp)")
c.legend(frameon=False,fontsize=6,loc="center left")
c.set_title("c   Weights learned from the other 96 genes",loc="left",fontsize=10)
locus=pd.read_table(root/"trajectory_locus_weight_summary.tsv")
for i,scope in enumerate(["all","discovery-disjoint"]):
    for model,dy,col in [("local",-.09,"#167477"),("distant",.09,"#ad582f")]:
        r=locus[(locus.scope==scope)&(locus.model==model)].iloc[0]
        d.plot([r.lower,r.upper],[i+dy,i+dy],color=col)
        d.scatter(r.difference,i+dy,color=col,label=model if i==0 else None)
d.axvline(0,color=".6",ls=":",lw=.8)
d.set(yticks=[0,1],yticklabels=["All (276)","Disjoint (105)"],ylim=(-.4,1.4),xlabel="Excess error over\nfitted RNA alone (pp)")
d.legend(frameon=False,fontsize=7,loc="center right")
d.set_title("d   Weights learned within each exon",loc="left",fontsize=10)
for axis in (a,b,c,d):axis.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/f"trajectory_prior_rna_figure.{ext}",bbox_inches="tight")
