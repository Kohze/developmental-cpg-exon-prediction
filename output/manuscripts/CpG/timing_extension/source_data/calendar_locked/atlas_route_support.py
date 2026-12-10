"""Sensitivity to documented use of both splice routes before the target interval."""
import numpy as np
import pandas as pd
from nominate import OUT,put

def main():
    scored=pd.read_table(OUT/"atlas_pairing_scoring.tsv.gz")
    coeff=pd.read_table(OUT/"atlas_pairing_gene_errors.tsv").pivot(index="gene_id",columns="design",values="coefficient")
    samples=pd.read_table(OUT/"atlas_all_rna_specimens.tsv")
    with np.load(OUT/"atlas_all_route_counts.npz") as data:
        counts=data["counts"]
        ev=pd.Index(data["events"])
        assert np.array_equal(data["samples"],samples.sample_acc)
    reports=[]
    keep=np.zeros(len(scored),bool)
    for age,d in scored.groupby("start"):
        ids=ev.get_indexer(d.event)
        conditions=[]
        for tissue in ("forebrain","liver"):
            for time in (age-1,age):
                ix=samples.index[(samples.age==time)&(samples.tissue==tissue)]
                cc=counts[ids][:,:,ix]
                left,right,skip=cc.transpose(1,0,2)
                ok=(cc.min(axis=1)>=5)&(left+skip>=20)&(right+skip>=20)
                conditions.append(ok.sum(axis=1)>=2)
        keep[d.index]=np.any(conditions,axis=0)
    for panel,mask in [("all",np.ones(len(keep),bool)),("both routes before target",keep),("without prior dual-route support",~keep)]:
        x=scored[mask].copy()
        for design in coeff:
            x[design]=(x.target-x.prior*x.gene_id.map(coeff[design])).abs()
        x["equal"]=x.target.abs()
        err=x.groupby(["gene_id","event"])[["equal",*coeff]].mean().groupby("gene_id").mean()
        delta=err.distinct-err.reuse
        rng=np.random.default_rng(20261209)
        w=rng.multinomial(len(err),np.full(len(err),1/len(err)),size=2000)
        for aa,bb in [("distinct","reuse"),("distinct","equal"),("independent","reuse")]:
            delta=err[aa]-err[bb]
            reports.append((panel,len(x),x.event.nunique(),len(err),aa,bb,err[aa].mean(),err[bb].mean(),delta.mean(),
                          *np.quantile(w@delta/len(err),[.025,.975])))
    res=pd.DataFrame(reports,columns="panel contrasts events genes rule comparator mae comparator_mae delta low high".split())
    put(res,"atlas_route_support.tsv")
    print(res.round(3).to_string(index=False),flush=True)
if __name__=="__main__":
    main()
