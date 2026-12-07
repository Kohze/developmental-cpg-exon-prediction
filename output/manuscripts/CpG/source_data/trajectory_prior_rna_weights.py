"""Fit shrinkage weights for other genes and compare external prediction errors."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
d=pd.read_table(root/"trajectory_prior_rna_rows.tsv.gz")
keys=["gene","event","pair","step"]
# Each gene has one unit of weight, split equally at every level.
w=1/d.groupby(keys).step.transform("size")
for i in [3,2,1]:
    w=w/d.groupby(keys[:i])[keys[i]].transform("nunique")
assert np.allclose(w.groupby(d.gene).sum(),1)
genes,ix=np.unique(d.gene,return_inverse=True)
# A signed grid allows the direction of either predictor to reverse across genes.
grid=np.arange(-20,21)/20
records=[]
for model,feature in [("prior only",None),("prior + local","local_pred_enc"),("prior + distant","control_pred_enc")]:
    candidates=sorted(((a,b) for a in grid for b in (grid if feature else [0.])),
                      key=lambda pair:(sum(v*v for v in pair),abs(pair[1]),pair))
    for training in ["observed_enc","observed_ext"]:
        fit=[]
        test=[]
        for a,b in candidates:
            pred=a*d.prior.to_numpy()
            if feature:pred=pred+b*d[feature].to_numpy()
            fit.append(np.bincount(ix,weights=w*np.abs(pred-d[training])))
            test.append(np.bincount(ix,weights=w*np.abs(pred-d.observed_ext)))
        fit=np.asarray(fit)
        outside=fit.sum(axis=1,keepdims=True)-fit
        chosen=np.argmin(outside,axis=0)
        for i,k in enumerate(chosen):
            records.append([genes[i],model,training,*candidates[k],test[k][i]])
result=pd.DataFrame(records,columns=["gene","model","training","rna_weight","cpg_weight","heldout_mae"])
result.to_csv(root/"trajectory_prior_rna_weights.tsv",sep="\t",index=False)
print(result.groupby(["training","model"]).agg({"heldout_mae":"mean","rna_weight":["min","median","max"],"cpg_weight":["min","median","max"]}).round(4))
