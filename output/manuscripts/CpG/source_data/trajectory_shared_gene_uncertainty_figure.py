"""Estimate paired uncertainty for the incremental CpG score in genes shared by both strata."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
raw=pd.read_table(root/"trajectory_prior_rna_rows.tsv.gz")
fits=pd.read_table(root/"trajectory_prior_rna_weights.tsv").query("training=='observed_enc'")
raw["context"]=np.where(raw.pair.str.contains("liver"),"brain_liver","brain_brain")
scores={}
for model in ["prior only","prior + local"]:
    d=raw.merge(fits[fits.model==model],on="gene",validate="many_to_one")
    d["error"]=(d.prior*d.rna_weight+d.local_pred_enc*d.cpg_weight-d.observed_ext).abs()
    keys=["context","gene","event","pair","step"]
    e=d.groupby(keys).error.mean()
    for n in (4,3,2): e=e.groupby(level=keys[:n]).mean()
    scores[model]=e.unstack("context").dropna()
delta=scores["prior + local"]-scores["prior only"]
delta["brain_minus_liver_change"]=delta.brain_brain-delta.brain_liver
assert len(delta)==46
rng=np.random.default_rng(20261203)
rep=delta.to_numpy()[rng.integers(len(delta),size=(20000,len(delta)))].mean(axis=1)
out=pd.DataFrame({"estimate":delta.mean(),"lo":np.quantile(rep,.025,axis=0),"hi":np.quantile(rep,.975,axis=0)})
out.to_csv(root/"trajectory_shared_gene_uncertainty.tsv",sep="\t")
print(out.round(3))

# Display the same genes on both axes to preserve matching across tissue strata.
import matplotlib.pyplot as plt
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.8),layout="constrained")
for _,g in scores["prior only"].iterrows():
    a.plot([0,1],[g.brain_brain,g.brain_liver],color="#78848a",alpha=.32,lw=.8)
a.plot([0,1],scores["prior only"][["brain_brain","brain_liver"]].mean(),"-o",color="#115a62",lw=2)
a.set(xticks=[0,1],xticklabels=["Brain regions","Brain and liver"],xlim=(-.15,1.15),
      ylabel="Mean absolute prediction error (pp)",title="a   Prior RNA model")
b.axhline(0,color=".6",lw=.8)
b.axvline(0,color=".6",lw=.8)
b.scatter(delta.brain_brain,delta.brain_liver,s=19,color="#846443",alpha=.7)
b.scatter(delta.brain_brain.mean(),delta.brain_liver.mean(),marker="D",s=45,facecolor="white",edgecolor="#172428",label="Mean",zorder=3)
limit=1.1*np.abs(delta[["brain_brain","brain_liver"]].to_numpy()).max()
b.set(xlim=(-limit,limit),ylim=(-limit,limit),xlabel="Brain-region comparisons (pp)",ylabel="Brain-liver comparisons (pp)",title="b   Error change with local CpG")
b.legend(frameon=False,fontsize=8)
for ax in (a,b):ax.spines[["top","right"]].set_visible(False)
for ext in ("pdf","svg"):fig.savefig(root/("trajectory_shared_gene_uncertainty_figure."+ext))
