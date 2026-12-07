"""Transfer the frozen Tmem184b score to individual independently sorted cortical methylomes."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def read(name):return pd.read_table(root/name)
fit,=read("trajectory_tmem184b_paired_cutoffs.tsv").query("level=='stage means' and best_train").itertuples()
sites=read("trajectory_tmem184b_regional_thresholds.tsv").query("level=='stage means' and top").set_index("direction").pos0
dna=read("trajectory_tmem184b_sorted_dna.tsv.gz")
dna["depth"]=dna.m+dna.u
dna["protection"]=100*dna.m/dna.depth.where(dna.depth>0)
index=["cell","gsm"]
tables=[]
for label,site in sites.items():
    g=dna[dna.pos0==site].set_index(index)[["m","depth","protection"]].add_prefix(label+"_")
    tables.append(g)
z=pd.concat(tables,axis=1).reset_index()
assert len(z)==4 and z[["gain_depth","loss_depth"]].min().min()>=5
z["score"]=fit.weight*z.gain_protection+(1-fit.weight)*(100-z.loss_protection)
z["above_training_cutoff"]=z.score>=fit.cutoff
z.to_csv(root/"trajectory_tmem184b_sorted_score.tsv",sep="\t",index=False)
print(z.round(2).to_string(index=False))
# Retain the component contributions on their original score scale.
means=z.groupby("cell").mean(numeric_only=True)
gain=means.loc["neuron","gain_protection"]-means.loc["progenitor","gain_protection"]
loss=means.loc["neuron","loss_protection"]-means.loc["progenitor","loss_protection"]
print("gain, loss, weighted contributions",gain,loss,fit.weight*gain,-(1-fit.weight)*loss)
# Determine how frequently individual local sites separate the four preparations, by direction.
counts=dna.pivot(index="pos0",columns=index,values="depth")
meth=dna.pivot(index="pos0",columns=index,values="protection")
summary=[]
for depth in (5,10):
    q=meth.loc[counts.min(axis=1).ge(depth)&counts.notna().all(axis=1)]
    gap=q.progenitor.min(axis=1)-q.neuron.max(axis=1)
    gain_gap=q.neuron.min(axis=1)-q.progenitor.max(axis=1)
    obs=gap.get(sites.loss,np.nan)
    summary.append(dict(depth=depth,sites=len(q),lower_neurons=int(gap.gt(0).sum()),
                        higher_neurons=int(gain_gap.gt(0).sum()),loss_margin=obs,
                        as_large_loss=int((gap>=obs-1e-10).sum()) if np.isfinite(obs) else np.nan))
tab=pd.DataFrame(summary)
tab.to_csv(root/"trajectory_tmem184b_sorted_score_background.tsv",sep="\t",index=False)
print(tab.round(2).to_string(index=False))
