"""Compare cortical population means at E14.5 for two preselected CpGs and one cassette."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def read(name):return pd.read_table(root/name)
meta=read("trajectory_tmem184b_e145_sources.tsv")
sites=read("trajectory_tmem184b_regional_thresholds.tsv").query("level=='stage means' and top").set_index("direction").pos0
weight,=read("trajectory_tmem184b_paired_cutoffs.tsv").query("level=='stage means' and best_train").weight
d=meta[["gsm","group","rep"]].copy()
counts=read("trajectory_tmem184b_e145_cortical_counts.tsv.gz")
for side,pos in sites.items():
    c=counts[counts.pos0.eq(pos)][["gsm","modified","depth"]].set_index("gsm")
    for key in ["modified","depth"]:
        d[side+"_"+key]=d.gsm.map(c[key]).fillna(0).astype(int)
    d[side]=100*d[side+"_modified"]/d[side+"_depth"].replace(0,np.nan)
d["score"]=weight*d.gain+(1-weight)*(100-d.loss)
d["both_depth5"]=d[["gain_depth","loss_depth"]].min(axis=1)>=5
d.to_csv(root/"trajectory_tmem184b_e145_cortical_scores.tsv",sep="\t",index=False)
print(d.round(2).to_string(index=False))
rna=read("trajectory_tmem184b_e145_cortical_rna.tsv")
assert len(rna)==18 and rna.left_skip.eq(rna.right_skip).all()
for side in ("left","right"):
    rna[side]=100*rna[side+"_inc"]/(rna[side+"_inc"]+rna[side+"_skip"])
rna["inclusion"]=(rna.left+rna.right)/2
g=rna.groupby(["series","group"]).inclusion.agg(["count","mean","min","max"])
g.to_csv(root/"trajectory_tmem184b_e145_cortical_rna_summary.tsv",sep="\t")
print(g.round(2).to_string())
# Compare the loss-site contrast to every shared, adequately covered local dyad.
other=read("trajectory_tmem184b_sorted_dna.tsv.gz").rename(columns={"m":"modified","cell":"group"})
other["depth"]=other.modified+other.u
pairs=[]
for label,frame,precursor,neuron in [("E14.5",counts,"NSC","PN"),("E15.5",other,"progenitor","neuron")]:
    f=frame[frame.group.isin([precursor,neuron])].copy()
    f["value"]=100*f.modified/f.depth.replace(0,np.nan)
    ids=f.groupby("group").gsm.nunique()
    m=f.pivot(index="pos0",columns=["group","gsm"],values="value")
    coverage=f.pivot(index="pos0",columns=["group","gsm"],values="depth").fillna(0)
    assert m.shape[1]==ids.sum()
    gap=(m[precursor].min(axis=1)-m[neuron].max(axis=1)).where(coverage.min(axis=1)>=5)
    pairs.append(gap.rename(label))
cross=pd.concat(pairs,axis=1).dropna()
cross.to_csv(root/"trajectory_tmem184b_e145_cortical_two_study_gaps.tsv",sep="\t")
observed=cross.loc[sites.loss]
print("Common sites, both margins positive, both at least selected-site size:",
      len(cross),int((cross>0).all(axis=1).sum()),int(cross.ge(observed-1e-8).all(axis=1).sum()))
print(observed)
print(d.groupby("group").loss.mean())
