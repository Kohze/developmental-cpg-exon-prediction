"""Fit calendar-locked, matched-pair-held-out weights and score separate-atlas RNA."""
from itertools import combinations,product
import numpy as np
import pandas as pd
from nominate import OUT,TISSUES,put

PAIRS=list(combinations(TISSUES,2))
GRID=np.array(sorted(product(np.arange(-20,21)/20,repeat=2),
                     key=lambda v:(v[0]**2+v[1]**2,abs(v[1]),v)))
ZERO=np.where(np.all(GRID==0,axis=1))[0][0]
RNA=np.flatnonzero(GRID[:,1]==0)
RNG=20261209
RNA_INPUT=OUT

def rna_stage(series,selected):
    using=pd.read_table(RNA_INPUT/(series+"_rna_specimens.tsv"))
    markers=pd.Index(selected.event)
    with np.load(RNA_INPUT/(series+"_route_counts.npz")) as data:
        ix=pd.Index(data["events"]).get_indexer(markers)
        assert min(ix)>=0
        assert np.array_equal(data["samples"],using.sample_acc)
        left,right,skip=data["counts"][ix].transpose(1,0,2)
    ok=((left+skip)>=20)&((right+skip)>=20)
    val=50*(left/np.maximum(left+skip,1)+right/np.maximum(right+skip,1))
    val[~ok]=np.nan
    stages={}
    for (tissue,age),part in using.groupby(["tissue","age"]):
        x=val[:,part.sort_values("sample_acc").index]
        n=np.sum(np.isfinite(x),axis=1)
        mean=np.divide(np.nansum(x,axis=1),n,out=np.full(len(n),np.nan),where=n>=2)
        half=(x[:,1]-x[:,0])/2 if x.shape[1]==2 else np.full(len(n),np.nan)
        stages[tissue,age]=(mean,half,n)
    return stages

def build():
    selected=pd.read_table(OUT/"early_disjoint_pairs.tsv").sort_values("gene_id").reset_index(drop=True)
    n=len(selected)
    dn=pd.read_table(OUT/"selected_site_measurements.tsv.gz")
    mat=dn.groupby(["gene_id","tissue","age"]).pct.agg(["count","mean"])
    mat=mat["mean"].where(mat["count"]==2)
    def methyl(tissue,age):
        return mat.reindex(pd.MultiIndex.from_arrays([selected.gene_id,[tissue]*n,[age]*n])).to_numpy()
    partner=pd.Index(selected.gene_id).get_indexer(selected.partner)
    assert np.array_equal(partner[partner],np.arange(n))
    fetal,atlas=[rna_stage(k,selected) for k in ["fetal","atlas"]]
    null=np.full(n,np.nan)
    def rna(x,t,a,k=0):
        return x.get((t,a),(null,null,null))[k]
    rows=[]
    for start in [12.5,13.5,14.5,15.5]:
        for a,b in PAIRS:
            row=selected[["gene_id","gene","event","discovery","pair_id"]].copy()
            row["start"]=start
            row["tissue_pair"]=a+" / "+b
            row["in_discovery"]=(row.discovery==a)|(row.discovery==b)
            row["atlas_mapped"]=not "midbrain" in (a,b)
            row["stable"]=row.atlas_mapped & ~((start==15.5) & ("hindbrain" in (a,b)))
            for name,lo,hi,d in [("prior",start-1,start,fetal),("fetal_y",start,start+1,fetal),
                                  ("atlas_y",start,start+1,atlas)]:
                row[name]=(rna(d,b,hi)-rna(d,b,lo))-(rna(d,a,hi)-rna(d,a,lo))
            row["ha"]=rna(fetal,a,start,1)
            row["hb"]=rna(fetal,b,start,1)
            for clock,lo,hi in [("lag",start-1,start),("current",start,start+1)]:
                def calc(t):
                    delta=methyl(t,hi)-methyl(t,lo)
                    return (np.clip(selected.rna_delta*delta/selected.delta,-100,100),
                            np.clip(selected.rna_delta*delta[partner]/selected.delta.to_numpy()[partner],-100,100))
                local_a,dist_a=calc(a)
                local_b,dist_b=calc(b)
                row[clock+"_local"]=local_b-local_a
                row[clock+"_dist"]=dist_b-dist_a
            rows.append(row)
    data=pd.concat(rows,ignore_index=True)
    put(data,"calendar_contrasts.tsv.gz")
    return data

def weights(rows):
    # One event per nominated gene. Each tissue pair and each age within pair get equal weight.
    return (1/rows.groupby(["gene_id","tissue_pair"]).gene_id.transform("size")
            /rows.groupby("gene_id").tissue_pair.transform("nunique")).to_numpy()

def fit(train,held_pairs,feature,return_cost=False):
    d=train.sort_values("pair_id")
    ids,start=np.unique(d.pair_id,return_index=True)
    ix=pd.Index(ids).get_indexer(held_pairs)
    x,z,y=d.prior.to_numpy(),d[feature].to_numpy(),d.fetal_y.to_numpy()
    w=weights(d)
    costs=np.zeros((len(ids),len(GRID)))
    offsets=[j*d.hb.to_numpy()-i*d.ha.to_numpy() for i,j in product([-1,1],repeat=2)]
    for p in range(0,len(GRID),48):
        coeff=GRID[p:p+48]
        err=np.zeros((len(d),len(coeff)))
        # Independent choices at the middle age, conditional on the observed pair in each tissue.
        center=y[:,None]-x[:,None]*coeff[:,0]-z[:,None]*coeff[:,1]
        for pre,post in product(offsets,repeat=2):
            err+=np.abs(center-pre[:,None]*coeff[:,0]-post[:,None])
        costs[:,p:p+len(coeff)]=np.add.reduceat(err*(w[:,None]/16),start,axis=0)
    if return_cost:
        return ids,costs
    loo=np.repeat(costs.sum(axis=0)[None,:],len(ix),axis=0)
    loo[ix>=0]-=costs[ix[ix>=0]]
    def solve(grid):
        vals=loo[:,grid]
        return grid[(vals<=vals.min(axis=1,keepdims=True)+1e-10).argmax(axis=1)]
    return solve(RNA),solve(np.arange(len(GRID)))

def predict(data):
    obs=[]; fits=[]; logs=[]
    for clock in ["lag","current"]:
        loc,dist=clock+"_local",clock+"_dist"
        # No later DNA or source RNA determines eligibility in the earlier-DNA analysis.
        base=data.dropna(subset=["prior",loc,dist])
        for age in [14.5,15.5]:
            scored=base.loc[(base.start==age)&base.atlas_mapped].dropna(subset=["atlas_y"]).copy()
            held=np.sort(scored.pair_id.unique())
            for scheme,latest in [("past",age),("disjoint",age-1-.01)]:
                train=base.loc[base.start+1<=latest].dropna(subset=["ha","hb","fetal_y"])
                if train.empty:
                    logs.append((clock,age,scheme,0,0,0,""))
                    continue
                levels=",".join(str(a) for a in sorted(train.start.unique()))
                logs.append((clock,age,scheme,len(train),train.gene_id.nunique(),len(scored),levels))
                report=scored.copy()
                report["timing"]=clock
                report["training"]=scheme
                report["equal"]=0.
                report["unscaled"]=report.prior
                rowid=pd.Index(held).get_indexer(report.pair_id)
                for local,var in [("local",loc),("distant",dist)]:
                    raw,full=fit(train,held,var)
                    if local=="local":
                        baseline=raw
                        report["rna"]=report.prior*GRID[raw,0][rowid]
                    else:
                        assert np.array_equal(raw,baseline)
                    report[local]=report.prior*GRID[full,0][rowid]+report[var]*GRID[full,1][rowid]
                    for j,cluster in enumerate(held):
                        fits.append((clock,age,scheme,cluster,local,GRID[raw[j],0],*GRID[full[j]],levels,
                                     len(train.loc[train.pair_id!=cluster]),train.loc[train.pair_id!=cluster,"gene_id"].nunique()))
                obs.append(report)
    put(pd.DataFrame(logs,columns="timing score_age training training_rows training_genes scored_rows training_target_starts".split()),
        "calendar_folds.tsv")
    put(pd.DataFrame(fits,columns="timing score_age training held_pair feature rna_only_weight rna_weight dna_weight train_target_starts train_rows train_genes".split()),
        "calendar_weights.tsv")
    o=pd.concat(obs)
    put(o,"calendar_predictions.tsv.gz")
    return o

def summarize(obs):
    scores=[];effects=[];genes=[]
    for (clock,scheme),sub in obs.groupby(["timing","training"]):
        panels=[("stable",sub.stable),("stable, discovery tissue excluded",sub.stable & ~sub.in_discovery),
                ("dissection changed",~sub.stable),("stable at 14.5",sub.stable&(sub.start==14.5)),
                ("stable at 15.5",sub.stable&(sub.start==15.5))]
        for panel,keep in panels:
            g=sub.loc[keep].copy()
            if g.empty:continue
            for rule in ["rna","equal","unscaled","local","distant"]:
                g[rule]=(g[rule]-g.atlas_y).abs()
            vals=["equal","unscaled","rna","local","distant"]
            err=g.groupby(["gene_id","pair_id","tissue_pair"])[vals].mean().groupby(["gene_id","pair_id"]).mean().reset_index()
            genes.append(err.assign(timing=clock,training=scheme,panel=panel))
            cluster=err.groupby("pair_id")[vals].sum()
            n=err.groupby("pair_id").size().to_numpy()
            rng=np.random.default_rng(RNG)
            draws=rng.multinomial(len(n),np.full(len(n),1/len(n)),size=10000)
            sampled=(draws@cluster.to_numpy())/(draws@n)[:,None]
            avg=err[vals].mean()
            for rule in vals:scores.append((clock,scheme,panel,len(g),len(err),len(n),rule,avg[rule]))
            for a,b in [("rna","equal"),("local","rna"),("distant","rna"),("local","distant"),("local","equal")]:
                delta=sampled[:,vals.index(a)]-sampled[:,vals.index(b)]
                bounds=np.quantile(delta,[.025,.975])
                effects.append((clock,scheme,panel,len(g),len(err),len(n),a,b,avg[a]-avg[b],*bounds))
    put(pd.concat(genes),"calendar_gene_errors.tsv")
    put(pd.DataFrame(scores,columns="timing training panel contrasts genes clusters rule mae".split()),"calendar_scores.tsv")
    out=pd.DataFrame(effects,columns="timing training panel contrasts genes clusters rule comparison delta low high".split())
    put(out,"calendar_comparisons.tsv")
    print(out[out.panel.eq("stable")].round(3).to_string(index=False),flush=True)

if __name__=="__main__":
    summarize(predict(build()))
