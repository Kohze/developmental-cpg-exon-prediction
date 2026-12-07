from io import StringIO
from pathlib import Path
import pandas as pd
import requests
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
x=pd.read_table(root/"fn1_kidney_eda_iiics_external.tsv")
y=pd.read_table(root/"fn1_kidney_eda_iiics.tsv")
ageorder=x.groupby(["phase","day","age"]).size().index.get_level_values("age").tolist()
y["age"]=y.stage.map({"embryonic 14.5 days":"E14.5","embryonic 15.5 days":"E15.5","embryonic 16.5 days":"E16.5","postnatal 0 days":"P0"})
# Enumerate all introns overlapping the shared genomic splice donor before recalculating the denominator.
audit_cache=root/"fn1_kidney_donor_query.tsv.gz"
if audit_cache.exists():
    hits=pd.read_table(audit_cache)
else:
    res=requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron",params=dict(regions="chr1:71598373-71598373",fields="chromosome,start,end,strand,samples",sids=",".join(map(str,x.rail_id))),timeout=90)
    res.raise_for_status()
    hits=pd.read_csv(StringIO(res.text),sep="\t").query("end==71598373 and strand=='-'")
    hits.to_csv(audit_cache,sep="\t",index=False,compression="gzip")
totals={sid:0 for sid in x.rail_id}
for h in hits.itertuples():
    for item in h.samples.strip(",").split(","):
        sid,n=map(int,item.split(":"))
        if sid in totals:totals[sid]+=n
x["other"]=x.rail_id.map(totals)-x[["V0","V95","V120"]].sum(axis=1)
assert x.other.ge(0).all()
out=[]
for study,data in [("ENCODE",y),("ERP108893",x)]:
    data=data.copy()
    total=data[["V0","V95","V120"]].sum(axis=1)
    for k in ["V0","V95","V120"]:data[k+"_pct"]=100*data[k]/total
    for side in ["left","right"]:
        inc=data["EDA_"+side]
        data["EDA_"+side+"_pct"]=100*inc/(inc+data.EDA_skip)
    for age,g in data.groupby("age"):
        out.append(dict(study=study,age=age,n=len(g),minimum_IIICS_depth=total[g.index].min(),**g[[k+"_pct" for k in ["V0","V95","V120","EDA_left","EDA_right"]]].mean().to_dict(),other_donor_reads=g.other.sum() if study=="ERP108893" else None))
st=pd.DataFrame(out)
st.to_csv(root/"fn1_kidney_eda_iiics_stage_means.tsv",sep="\t",index=False)
print("Other / total donor reads:",x.other.sum(),sum(totals.values()))
print(st[st.age.isin(["P0","P63"])].round(2).to_string(index=False))

# Compare V120 directly with V0, the pair in the published perturbation.
checks=[]
for source,data in [("ENCODE",y),("ERP108893",x)]:
    data=data.copy()
    data["V120_two_form_pct"]=100*data.V120/(data.V120+data.V0)
    data["min_depth"]=pd.concat([data.V120+data.V0,data.EDA_left+data.EDA_skip,data.EDA_right+data.EDA_skip],axis=1).min(axis=1)
    for minimum in [1,20]:
        for age,g in data[data.min_depth.ge(minimum)].groupby("age"):
            checks.append(dict(study=source,minimum_depth=minimum,age=age,n=len(g),
                V120_two_form_pct=g.V120_two_form_pct.mean(),EDA_left_pct=(100*g.EDA_left/(g.EDA_left+g.EDA_skip)).mean(),
                EDA_right_pct=(100*g.EDA_right/(g.EDA_right+g.EDA_skip)).mean()))
pd.DataFrame(checks).to_csv(root/"fn1_kidney_eda_iiics_two_forms.tsv",sep="\t",index=False)

from matplotlib.lines import Line2D
import numpy as np
fig,axes=plt.subplots(3,1,figsize=(8,8),sharex=True,layout="constrained")
colors=["#155d6a","#ad542d","#6c5687"]
panels=[("a   EDA inclusion",["EDA_left","EDA_right"],["Left junction","Right junction"]),
        ("b   All three IIICS forms",["V120","V95","V0"],["V120","V95","V0"]),
        ("c   V120 among V120 and V0",["V120_binary"],["V120 / (V120 + V0)"])]
for ax,(title,fields,labels) in zip(axes,panels):
    for data,marker,shift in [(x,"o",-.09),(y,"s",.09)]:
        for field,color in zip(fields,colors):
            if field.startswith("EDA_"):
                values=100*data[field]/(data[field]+data.EDA_skip)
            elif field=="V120_binary":
                values=100*data.V120/(data.V120+data.V0)
            else:
                values=100*data[field]/data[["V120","V95","V0"]].sum(axis=1)
            series=data.assign(share=values).groupby("age").share
            means=series.mean().reindex(ageorder)
            positions=np.arange(len(ageorder))+shift
            if len(fields)==1:
                for age,individuals in series:
                    ax.scatter(ageorder.index(age)+shift+np.linspace(-.12,.12,len(individuals)),individuals,s=11,marker=marker,color=color,alpha=.45)
            ax.plot(positions,means,color=color,marker=marker,ms=4,mfc=color if marker=="o" else "white",lw=1.1 if marker=="o" else 0)
    ax.set(title=title,ylabel="Share (%)",ylim=(-3,104) if ax!=axes[2] else (75,101))
    ax.spines[["top","right"]].set_visible(False)
    if len(fields)>1:
        ax.legend(handles=[Line2D([],[],color=c,label=l) for c,l in zip(colors,labels)],loc="center left",frameon=False,ncol=len(fields))
axes[-1].set_xticks(range(len(ageorder)),ageorder,rotation=35)
axes[-1].set_xlabel("Kidney developmental stage (ordinal)")
fig.suptitle("Developmental Fn1 splice usage in mouse kidney")
axes[0].legend(handles=[Line2D([],[],color=c,label=l) for c,l in zip(colors,panels[0][2])]+
    [Line2D([],[],color=".25",marker=m,mfc=fill,ls="none",label=l) for m,fill,l in [("o",".25","ERP108893"),("s","white","ENCODE")]],
    loc="lower left",frameon=False,ncol=2,fontsize=8)
fig.savefig(root/"fn1_kidney_eda_iiics_trajectory.pdf")
fig.savefig(root/"fn1_kidney_eda_iiics_trajectory.svg")
