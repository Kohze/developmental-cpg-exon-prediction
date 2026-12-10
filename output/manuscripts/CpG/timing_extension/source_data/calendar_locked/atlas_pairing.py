"""Fit the pairing experiment in independent four-specimen training tissue groups."""
from itertools import product
import argparse
import numpy as np
import pandas as pd
from nominate import OUT,ANNOT,put

GRID=np.asarray(sorted(np.arange(-20,21)/20,key=lambda x:(abs(x),x)))
NAMES=["mean","reuse","distinct","independent"]
CH=list(product(range(4),repeat=2))

def load(prefix,events):
    sm=pd.read_table(OUT/(prefix+"_rna_specimens.tsv"))
    with np.load(OUT/(prefix+"_route_counts.npz")) as data:
        ix=pd.Index(data["events"]).get_indexer(events)
        assert ix.min()>=0 and np.array_equal(data["samples"],sm.sample_acc)
        l,r,s=data["counts"][ix].transpose(1,0,2)
    ok=((l+s)>=20)&((r+s)>=20)
    x=50*(l/np.maximum(l+s,1)+r/np.maximum(r+s,1))
    x[~ok]=np.nan
    return {(t,a):x[:,g.sort_values("sample_acc").index] for (t,a),g in sm.groupby(["tissue","age"])}

def avg(x):
    n=np.isfinite(x).sum(axis=1)
    return np.divide(np.nansum(x,axis=1),n,out=np.full(len(n),np.nan),where=n>=2)

def tissue_contrast(stage,age):
    return avg(stage["liver",age])-avg(stage["forebrain",age])

def first_four(stage,tissue):
    x=stage[tissue,11.5]
    sort=np.argsort(np.where(np.isfinite(x),np.arange(x.shape[1]),np.inf),axis=1,kind="stable")
    return np.take_along_axis(x,sort[:,:4],axis=1)

def main(draws=2000):
    data=pd.read_table(ANNOT,usecols=["event","gene_id","gene","chrom"])
    data=data.loc[data.chrom.str.fullmatch(r"chr(?:[1-9]|1[0-9])") & data.gene.notna()].reset_index(drop=True)
    a,f=[load(s,data.event) for s in ["atlas_all","fetal"]]
    early,late=[tissue_contrast(a,age) for age in [10.5,12.5]]
    xa,xb=[first_four(a,t) for t in ["forebrain","liver"]]
    ok=np.isfinite(early+late)&np.isfinite(xa).all(axis=1)&np.isfinite(xb).all(axis=1)
    train=data.loc[ok].copy()
    u,v=early[ok],late[ok]
    mid=np.stack([xb[ok,j]-xa[ok,i] for i,j in CH])
    m=mid.mean(axis=0)
    loss=[np.abs((m-u)[:,None]*GRID-(v-m)[:,None])]
    for design in NAMES[1:]:
        accum=np.zeros_like(loss[0])
        n=0
        for i,first in enumerate(CH):
            for j,second in enumerate(CH):
                if design=="reuse" and first!=second:continue
                if design=="distinct" and (first[0]==second[0] or first[1]==second[1]):continue
                n+=1
                accum+=np.abs((mid[i]-u)[:,None]*GRID-(v-mid[j])[:,None])
        loss.append(accum/n)
        assert n=={"reuse":16,"distinct":144,"independent":256}[design]
    train["early"],train["middle"],train["late"]=u,m,v
    for j in range(4):
        train["brain_m"+str(j)]=xa[ok,j]
        train["liver_m"+str(j)]=xb[ok,j]
    put(train,"atlas_pairing_training.tsv.gz")
    scores=[]
    for age in [14.5,15.5]:
        earlier=tissue_contrast(a,age)-tissue_contrast(a,age-1)
        target=tissue_contrast(f,age+1)-tissue_contrast(f,age)
        keep=np.isfinite(earlier+target)
        scores.append(data[keep].assign(start=age,prior=earlier[keep],target=target[keep]))
    scored=pd.concat(scores,ignore_index=True)
    put(scored,"atlas_pairing_scoring.tsv.gz")
    genes=pd.Index(sorted(set(train.gene_id)|set(scored.gene_id)))
    train_genes=genes.isin(train.gene_id)
    seen=genes.isin(scored.gene_id)
    obj=[]
    for x in loss:
        obj.append(pd.DataFrame(x).groupby(train.gene_id.to_numpy()).mean().reindex(genes).fillna(0.).to_numpy())
    del loss
    def score_cost(rows):
        diff=np.abs(rows.prior.to_numpy()[:,None]*GRID-rows.target.to_numpy()[:,None])
        tab=pd.DataFrame(diff)
        tab["event"],tab["gene_id"]=rows.event.to_numpy(),rows.gene_id.to_numpy()
        return tab.groupby(["gene_id","event"]).mean().groupby("gene_id").mean().reindex(genes).fillna(0).to_numpy()
    err=score_cost(scored)
    draws=int(draws)
    rng=np.random.default_rng(20261209)
    n=len(genes); index=np.arange(n)
    # Membership in a panel is determined by observed sampling availability, not error magnitude.
    panels={"all":seen,"gene absent from training":seen&~train_genes,"gene represented in training":seen&train_genes}
    report=[];gout=[];boot=[]
    point={}
    lower=lambda x:(x<=x.min(axis=1,keepdims=True)+1e-10).argmax(axis=1)
    for design,mat in zip(NAMES,obj):
        chosen=lower(mat.sum(axis=0)-mat)
        point[design]=chosen
        g=pd.DataFrame({"gene_id":genes,"design":design,"coefficient":GRID[chosen],"error":err[index,chosen],
                        "zero_error":err[:,0],"in_training":train_genes,"scored":seen})
        gout.append(g[seen])
        for panel,mask in panels.items():
            cnt=scored.gene_id.isin(genes[mask])
            report.append((panel,design,int(mask.sum()),scored.loc[cnt,"event"].nunique(),int(cnt.sum()),len(train),
                           train.gene_id.nunique(),np.median(GRID[chosen[mask]]),g.loc[mask,"error"].mean(),err[mask,0].mean()))
    put(pd.concat(gout),"atlas_pairing_gene_errors.tsv")
    put(pd.DataFrame(report,columns="panel design scored_genes scored_events scored_contrasts training_events training_genes median_weight mae zero_mae".split()),
        "atlas_pairing_scores.tsv")
    # Independently reweight the union of calibration and scoring genes in each draw.
    # A scored gene's full multiplicity is removed from training for its own prediction.
    stats={p:{k:np.empty(draws) for k in ["equal",*NAMES]} for p in panels}
    for begin in range(0,draws,32):
        stop=min(draws,begin+32)
        res=rng.multinomial(n,np.full(n,1/n),size=stop-begin)
        for p,mask in panels.items():
            stats[p]["equal"][begin:stop]=(res[:,mask]@err[mask,0])/res[:,mask].sum(axis=1)
        for name,mat in zip(NAMES,obj):
            total=res @ mat
            for b,c in enumerate(res):
                choose=lower(total[b]-c[:,None]*mat)
                e=err[index,choose]
                for p,mask in panels.items():
                    stats[p][name][begin+b]=np.dot(c[mask],e[mask])/c[mask].sum()
    for p,mask in panels.items():
        point_vals={k:err[index,np.asarray(w)][mask].mean() for k,w in point.items()}
        point_vals["equal"]=err[mask,0].mean()
        for x,y in [("distinct","reuse"),("independent","reuse"),("distinct","independent"),
                    ("mean","equal"),("reuse","equal"),("distinct","equal"),("independent","equal")]:
            delta=stats[p][x]-stats[p][y]
            boot.append((p,int(mask.sum()),x,y,point_vals[x]-point_vals[y],*np.quantile(delta,[.025,.975]),draws))
    out=pd.DataFrame(boot,columns="panel genes rule comparator delta lower upper refits".split())
    put(out,"atlas_pairing_refits.tsv")
    print(pd.DataFrame(report).to_string(index=False),flush=True)
    print(out[out.panel=="all"].round(3).to_string(index=False),flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--draws",type=int,default=2000)
    main(ap.parse_args().draws)
