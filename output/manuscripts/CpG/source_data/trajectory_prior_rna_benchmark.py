"""Use the preceding ENCODE interval as a frozen tissue-pair RNA predictor."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
raw=pd.read_table(root/"trajectory_all_tissue_differences.tsv.gz")
key=["gene","event","pair","step"]
prev=raw[key+["observed_enc"]].drop_duplicates()
assert not prev.duplicated(key).any()
prev["step"]+=1
d=raw.merge(prev.rename(columns={"observed_enc":"prior"}),on=key,validate="many_to_one")
d["equal"]=0.
d["blend"]=(d.prior+d.local_pred_enc)/2
d["control_blend"]=(d.prior+d.control_pred_enc)/2
d["half_prior"]=d.prior/2
models=["equal","prior","local_pred_enc","control_pred_enc","half_prior","blend","control_blend"]
err=d[models].sub(d.observed_ext,axis=0).abs()
err[key]=d[key]
cases=err.groupby(key)[models].mean()
by_gene=cases.groupby(level=["gene","event","pair"]).mean().groupby(level=["gene","event"]).mean().groupby(level="gene").mean()
rows=[]
rng=np.random.default_rng(20261202)
weights=rng.multinomial(len(by_gene),np.full(len(by_gene),1/len(by_gene)),size=10000)/len(by_gene)
for model in models:
    diff=by_gene[model]-by_gene.prior
    lo,hi=np.quantile(weights@diff,[.025,.975])
    added=by_gene[model]-by_gene.half_prior
    alo,ahi=np.quantile(weights@added,[.025,.975])
    rows.append([model,len(by_gene),len(cases),by_gene[model].mean(),diff.mean(),lo,hi,added.mean(),alo,ahi])
out=pd.DataFrame(rows,columns="model genes contrasts mae difference_from_prior lower upper difference_from_half_prior lower_half upper_half".split())
d.to_csv(root/"trajectory_prior_rna_rows.tsv.gz",sep="\t",index=False)
out.to_csv(root/"trajectory_prior_rna_summary.tsv",sep="\t",index=False)
print(out.round(3).to_string(index=False))
print(d.query("gene=='Dync1i2' and step==2 and fid==165")[["pair","observed_ext","prior","local_pred_enc"]].to_string(index=False))
