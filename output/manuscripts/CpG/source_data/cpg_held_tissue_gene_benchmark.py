"""Fit shrinkage only in other genes and other tissues and compare controls on identical rows."""
import hashlib
import numpy as np
import pandas as pd
from all_switches_rna_catalogue import DEST,write_table

def gene_mean(d,cols):
    return d.groupby(["gene","event","tissue"])[cols].mean().groupby(["gene","event"]).mean().groupby("gene").mean()

def main():
    orig=pd.read_table(DEST/"cpg_external_12_13_predictions.tsv.gz")
    strict=pd.read_table(DEST/"cpg_external_12_13_predictions_depth_matched.tsv.gz")
    keys=["fid","tissue"]
    subset=orig.merge(strict[keys],on=keys,validate="one_to_one")
    strict=strict.merge(subset[keys],on=keys,validate="one_to_one")
    records=[]
    for label,tab in [("original_controls",subset),("depth_matched_controls",strict)]:
        g=gene_mean(tab,["local_error","control_error","zero_error"])
        records.append(dict(matching=label,n=len(tab),genes=len(g),**g.mean().to_dict()))
    assert np.isclose(records[0]["local_error"],records[1]["local_error"])
    write_table(pd.DataFrame(records),"cpg_external_control_common_support.tsv")
    outputs=[]
    for label,data in [("original",orig),("depth_matched",strict)]:
        z=data.copy()
        z["fold"]=z.gene.map(lambda g:int(hashlib.sha256(g.encode()).hexdigest()[:8],16)%5)
        z["age_gap"]=12.5-z["first"]
        z["brain_discovery"]=z.discovery.isin(["hindbrain","forebrain","midbrain"]).astype(int)
        z["discovery_same_age"]=z.age_gap.eq(0).astype(int)
        for tissue in z.tissue.unique():
            for fold in sorted(z.fold.unique()):
                test=z[z.tissue.eq(tissue)&z.fold.eq(fold)]
                if test.empty:continue
                train=z[z.tissue.ne(tissue)&z.fold.ne(fold)].copy()
                assert set(test.gene).isdisjoint(train.gene)
                n1=train.groupby(["gene","event","tissue"]).fid.transform("size")
                n2=train.groupby(["gene","event"]).tissue.transform("nunique")
                n3=train.groupby("gene").event.transform("nunique")
                w=np.sqrt(1/(n1*n2*n3))
                base=["discovery_rna","age_gap","discovery_same_age","brain_discovery"]
                for model,feat in [("prior",base),("control",base+["control_pred"]),("local",base+["local_pred"]),("both",base+["control_pred","local_pred"])]:
                    x=np.column_stack([np.ones(len(train)),train[feat]])
                    xt=np.column_stack([np.ones(len(test)),test[feat]])
                    coef=np.linalg.lstsq(x*w.to_numpy()[:,None],train.observed*w,rcond=None)[0]
                    pred=np.clip(xt@coef,-100,100)
                    outputs.append(test[["gene","event","tissue","fid","observed","fold"]].assign(matching=label,model=model,pred=pred))
    data=pd.concat(outputs)
    write_table(data,"cpg_external_joint_holdout_predictions.tsv.gz")
    rows=[];rng=np.random.default_rng(9072)
    for name,v in data.groupby("matching"):
        p=v.pivot(index=["gene","event","tissue","fid","observed"],columns="model",values="pred").reset_index()
        for col in ["prior","control","local","both"]:p[col]=abs(p[col]-p.observed)
        p["zero"]=abs(p.observed)
        g=gene_mean(p,["prior","control","local","both","zero"])
        for a,b in [("both","control"),("local","prior"),("control","prior"),("both","zero")]:
            delta=g[a]-g[b]
            boot=rng.choice(delta,(5000,len(g)),replace=True).mean(axis=1)
            rows.append(dict(matching=name,genes=len(g),rows=len(p),model=a,comparator=b,MAE=g[a].mean(),comparator_MAE=g[b].mean(),
                             difference=delta.mean(),lo=np.quantile(boot,.025),hi=np.quantile(boot,.975)))
    write_table(pd.DataFrame(rows),"cpg_external_joint_holdout_summary.tsv")

if __name__=="__main__":main()
