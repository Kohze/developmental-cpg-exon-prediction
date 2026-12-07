"""Score frozen leave-gene-out ENCODE weights by tissue comparison in the external series."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
raw=pd.read_table(root/"trajectory_prior_rna_rows.tsv.gz")
fits=pd.read_table(root/"trajectory_prior_rna_weights.tsv").query("training=='observed_enc'")
keys=["gene","event","pair","step"]
rows=[]
for label,subset in [("all",raw),("brain regions only",raw[~raw.pair.str.contains("liver")]),("brain versus liver",raw[raw.pair.str.contains("liver")])]:
    errors={}
    for model in ["prior only","prior + local"]:
        d=subset.merge(fits[fits.model==model],on="gene",validate="many_to_one")
        d["err"]=(d.prior*d.rna_weight+d.local_pred_enc*d.cpg_weight-d.observed_ext).abs()
        means=d.groupby(keys).err.mean()
        for level in [3,2,1]:
            means=means.groupby(level=keys[:level]).mean()
        errors[model]=means
    difference=errors["prior + local"]-errors["prior only"]
    rng=np.random.default_rng(20261203)
    lo,hi=np.quantile(rng.choice(difference.to_numpy(),(10000,len(difference))).mean(axis=1),[.025,.975])
    rows.append([label,len(difference),len(subset[keys].drop_duplicates()),errors["prior only"].mean(),errors["prior + local"].mean(),difference.mean(),lo,hi])
out=pd.DataFrame(rows,columns="stratum genes contrasts prior_mae combined_mae difference lower upper".split())
out.to_csv(root/"trajectory_prior_rna_tissue_context.tsv",sep="\t",index=False)
print(out.round(3).to_string(index=False))
