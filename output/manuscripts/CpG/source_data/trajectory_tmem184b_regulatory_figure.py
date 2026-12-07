"""Show the relative locations and cluster accessibility of the two frozen Tmem184b-associated CpGs."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
fig=plt.figure(figsize=(7.1,7.1),layout="constrained")
grid=fig.add_gridspec(3,2,height_ratios=[1.15,1,1.35])
a,b=fig.add_subplot(grid[0,:]),fig.add_subplot(grid[1,:])
c,e=fig.add_subplot(grid[2,0]),fig.add_subplot(grid[2,1])
base=79340000
sites={"Loss":79342242,"Gain":79354783}
def kb(n):return (n-base)/1000
colors=["#8a412d","#15695e"]
for (label,pos),color in zip(sites.items(),colors):
    a.axvline(kb(pos),color=color,lw=1,ls="--")
    a.text(kb(pos),3.37,label+" CpG",ha="center",color=color,size=8)
genes=pd.read_table(root/"trajectory_tmem184b_regulatory_M21_genes.tsv")
for gene in ["Maff","Tmem184b"]:
    r=genes[genes.gene==gene].iloc[0]
    a.hlines(2.8,max(-1,kb(r.start)),min(28,kb(r.end)),color="0.35",lw=3)
    a.text((max(-1,kb(r.start))+min(28,kb(r.end)))/2,3.01,gene+("  >" if r.strand=="+" else "  <"),ha="center",size=8)
d=pd.read_table(root/"trajectory_tmem184b_regulatory_distances.tsv").drop_duplicates(["source","start","end"])
for y,source in [(2,"cCREregistry"),(1,"GSM4710395"),(0,"GSM4710396")]:
    for r in d[d.source==source].itertuples():
        a.plot([kb(r.start),kb(r.end)],[y,y],color="#4d6780",lw=4,solid_capstyle="butt")
a.scatter([kb(79363657)],[2.8],color="black",s=27,marker="D",zorder=4)
a.set(xlim=(-1,28),ylim=(-.4,3.8),yticks=[0,1,2,2.8],yticklabels=["ATAC rep 2","ATAC rep 1","cCRE registry","Genes"],xlabel="Position relative to mm10 chr15:79340000 (kb)",title="a   Genomic context")
pub=pd.read_table(root/"trajectory_tmem184b_regulatory_published_region.tsv").query("supplement==5")
clusters=["NSC","IPC","PN1","PN2","CR","IN","MG+Mural"]
for (label,pos),color in zip(sites.items(),colors):
    r,=pub[(pub.start<=pos)&(pub.end>=pos+2)].to_dict("records")
    b.scatter(np.arange(len(clusters))+(-.08 if label=="Loss" else .08),[r[k+"_accessibility"] for k in clusters],label=label+" site",color=color,s=32)
b.axhline(0,color="0.7",lw=.8)
b.set(xticks=range(7),xticklabels=clusters,ylabel="Published accessibility score",title="b   E14.5 cortical cell clusters")
b.legend(frameon=False,fontsize=8,ncol=2)
rna=pd.read_table(root/"trajectory_tmem184b_neurog2_library_scores.tsv").query("anchor==12").sort_values("gsm")
dna=pd.read_table(root/"trajectory_tmem184b_neurog2_nome_sites.tsv").query("site=='loss'").sort_values("gsm")
for i,r in enumerate(rna.itertuples()):
    c.plot([i-.13,i+.13],[r.left_inclusion,r.right_inclusion],color=".75",lw=.8)
    for off,pct,mark,label in [(-.13,r.left_inclusion,"o","Left"),(.13,r.right_inclusion,"s","Right")]:
        c.scatter(i+off,pct,marker=mark,color=colors[0 if off<0 else 1],s=25,label=label if i==0 else None)
for i,r in enumerate(dna.itertuples()):
    if r.calls:e.scatter(i,r.signal,color=colors[0],s=26)
    else:e.text(i,47,"No call",ha="center",size=8,rotation=90)
for ax in [c,e]:
    ax.set(xticks=range(4),xticklabels=["GFP 1","GFP 2","NGN2 1","NGN2 2"],xlim=(-.55,3.55),ylim=(-3,104))
c.set(ylabel="Exon inclusion (%)",title="c   RNA at 24 hours")
c.legend(frameon=False,fontsize=8)
e.set(ylabel="Loss-site protection (%)",title="d   DNA at 24 hours")
for ax in [a,b,c,e]:ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/("trajectory_tmem184b_regulatory_figure."+ext))
