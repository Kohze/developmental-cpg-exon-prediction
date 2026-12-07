"""Fit each nominated feature on nonoverlapping developmental blocks of its own exon."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
pairs=root/"cpg_discovery_depth_matched_pairs.tsv"
if not pairs.exists():pairs=root.parent/"all_switches_dec01"/pairs.name
keys=["gene","event","discovery","fid"]
meta=pd.read_table(pairs)[keys+["first","last","feature"]]
d=pd.read_table(root/"trajectory_prior_rna_rows.tsv.gz").merge(meta,on=keys,validate="many_to_one")
grid=np.arange(-20,21)/20
coeff=np.array(sorted(((a,b) for a in grid for b in grid),key=lambda v:(sum(x*x for x in v),abs(v[1]),v)))
rows=[]
for _,feature in d.groupby(keys):
    for step,test in feature.groupby("step"):
        # An observation uses stages step-1 and step for its RNA prior and
        # stages step and step+1 for its current contrast.
        train=feature[abs(feature.step-step)>=3]
        if train.step.nunique()<2:continue
        train_w=1/train.groupby("step").pair.transform("size").to_numpy()
        held=test.copy()
        stages=set(range(step-1,step+2))
        discovery={int(held.iloc[0][field]-10.5) for field in ["first","last"]}
        held["discovery_disjoint"]=not bool(stages & discovery)
        held["train_steps"]=",".join(map(str,sorted(train.step.unique())))
        for model,x in [("prior","prior"),("local","local_pred_enc"),("distant","control_pred_enc")]:
            weights=coeff[coeff[:,1]==0] if model=="prior" else coeff
            pred=weights@train[["prior",x]].to_numpy().T
            loss=np.abs(pred-train.observed_enc.to_numpy())@train_w
            a,b=weights[loss.argmin()]
            held[model+"_rna_weight"]=a
            held[model+"_cpg_weight"]=b
            held[model+"_error"]=abs(a*held.prior+b*held[x]-held.observed_ext)
        rows.append(held)
out=pd.concat(rows)
out.to_csv(root/"trajectory_locus_weight_transfer.tsv.gz",sep="\t",index=False)
summary=[]
for scope,sub in [("all",out),("discovery-disjoint",out[out.discovery_disjoint])]:
    cols=["prior_error","local_error","distant_error"]
    cases=sub.groupby(["gene","event","pair","step"])[cols].mean()
    genes=cases.groupby(level=["gene","event","pair"]).mean().groupby(level=["gene","event"]).mean().groupby(level="gene").mean()
    for model in ["local","distant"]:
        delta=genes[model+"_error"]-genes.prior_error
        boot=np.random.default_rng(413).choice(delta,size=(10000,len(delta))).mean(axis=1)
        summary.append([scope,model,len(genes),len(cases),genes.prior_error.mean(),genes[model+"_error"].mean(),delta.mean(),*np.quantile(boot,[.025,.975]),int((delta<0).sum())])
stats=pd.DataFrame(summary,columns="scope model genes cases prior_mae model_mae difference lower upper genes_improved".split())
stats.to_csv(root/"trajectory_locus_weight_summary.tsv",sep="\t",index=False)
print(stats.round(3).to_string(index=False))
