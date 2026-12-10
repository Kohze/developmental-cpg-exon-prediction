"""Transfer a frozen fetal site and matched distant CpG to independent lens RNA and DNA."""
import argparse
import numpy as np
import pandas as pd
from nominate import OUT,put,recount
from forecast import weights

GRID=np.asarray(sorted(np.arange(-20,21)/20,key=lambda x:(abs(x),x)))
RAW=OUT/"lens_raw"

def rna_counts(genes, recount_rna=False):
    dest=OUT/"lens_rna_observations.tsv.gz"
    if dest.exists() and not recount_rna:
        return pd.read_table(dest)
    m=pd.read_table(RAW/"MD.gz",usecols=["rail_id","sample_acc","sample_title"])
    info=m.sample_title.str.extract(r"^(E14\.5|E16\.5|E18\.5|P0\.5)(epi|fiber) rep(\d)$")
    assert info.notna().all().all()
    m["stage"]=info[0]
    m["tissue"]=info[1].replace("epi","epithelium")
    m["rep"]=info[2].astype(int)
    assert m.groupby(["stage","tissue"]).size().eq(3).all()
    sm,c=recount(genes,RAW,m)
    records=[]
    for i,r in enumerate(genes.itertuples()):
        l,ri,s=c[i]
        keep=((l+s)>=20)&((ri+s)>=20)
        p=50*(l/np.maximum(l+s,1)+ri/np.maximum(ri+s,1))
        records.append(sm.assign(gene_id=r.gene_id,event=r.event,left=l,right=ri,bypass=s,pct=np.where(keep,p,np.nan)))
    out=pd.concat(records)
    if dest.exists():
        keys=["gene_id","sample_acc"]
        fresh=out.set_index(keys,verify_integrity=True).sort_index()
        stored=pd.read_table(dest).set_index(keys,verify_integrity=True).sort_index()
        pd.testing.assert_frame_equal(fresh,stored,check_dtype=False)
    else:
        put(out,dest.name)
    return out

def delta(df,val,nmin):
    levels=df.groupby(["gene_id","tissue","stage"])[val].agg(["mean","count"])
    a=levels["mean"].where(levels["count"]>=nmin).unstack(["tissue","stage"])
    return (a["fiber","P0.5"]-a["fiber","E14.5"])-(a["epithelium","P0.5"]-a["epithelium","E14.5"])

def train_costs(train,feature,ids):
    t=train.sort_values("pair_id")
    w=weights(t)
    unique,index=np.unique(t.pair_id,return_index=True)
    errs=np.abs(t.fetal_y.to_numpy()[:,None]-t[feature].to_numpy()[:,None]*GRID)*w[:,None]
    table=pd.DataFrame(np.add.reduceat(errs,index,axis=0),index=unique).reindex(ids,fill_value=0)
    return table.to_numpy()

def main(recount_rna=False):
    g=pd.read_table(OUT/"early_disjoint_pairs.tsv").sort_values("gene_id").set_index("gene_id",drop=False)
    rna=rna_counts(g.reset_index(drop=True),recount_rna)
    dna=pd.read_table(OUT/"lens_dna_observations.tsv.gz")
    stages=["E14.5","P0.5"]
    ext=delta(rna.loc[rna.stage.isin(stages)],"pct",2)
    ids=pd.Index(sorted(g.pair_id.unique()))
    history=pd.read_table(OUT/"calendar_contrasts.tsv.gz")
    train=history.loc[history.start==12.5].dropna(subset=["current_local","current_dist","fetal_y"])
    costs=[train_costs(train,k,ids) for k in ["current_local","current_dist"]]
    outputs=[];tables=[];rates=[]
    for mode in ["ref_c","dyad"]:
        q=dna.groupby(["gene_id","tissue","stage"])[mode].agg(["count","mean"])
        q=q["mean"].where(q["count"]==3).unstack(["tissue","stage"]).reindex(g.index)
        d=g[["gene_id","gene","pair_id","partner","discovery","event"]].copy()
        d["target"]=ext.reindex(d.index)
        d["rna_eligible"]=d.target.notna()
        for key,donor in [("local",g.gene_id),("distant",g.partner)]:
            tissue=[]
            for tp in ["fiber","epithelium"]:
                v=q[tp,"P0.5"]-q[tp,"E14.5"]
                estimate=g.rna_delta*v.reindex(donor).to_numpy()/g.delta.reindex(donor).to_numpy()
                tissue.append(np.clip(estimate.to_numpy(),-100,100))
            d[key]=tissue[0]-tissue[1]
        d["local_dna_eligible"]=d.local.notna()
        d["distant_dna_eligible"]=d.distant.notna()
        rates.append([mode,len(d),d.rna_eligible.sum(),d.local_dna_eligible.sum(),d.distant_dna_eligible.sum(),
                      int(d[["target","local","distant"]].notna().all(axis=1).sum())])
        cols=["local","distant"]
        ev=d.dropna(subset=["target",*cols]).copy()
        cl=ids.get_indexer(ev.pair_id)
        lower=lambda x:(x<=x.min(axis=1,keepdims=True)+1e-10).argmax(axis=1)
        fit=[lower(mat.sum(axis=0)-mat) for mat in costs]
        for k,best in zip(cols,fit):
            ev[k+"_weight"]=GRID[best][cl]
            ev[k+"_shrunk"]=ev[k]*ev[k+"_weight"]
        ev["equal"]=0.
        outputs.append(ev.reset_index(drop=True).assign(dna_measure=mode))
        if ev.empty:continue
        errcols=["equal","local","distant","local_shrunk","distant_shrunk"]
        observed=(ev[errcols].sub(ev.target,axis=0)).abs().mean()
        rng=np.random.default_rng(20261209)
        reps=2000
        cold=np.empty((reps,len(errcols)))
        warm=np.empty_like(cold)
        unscaled=ev[errcols].sub(ev.target,axis=0).abs().to_numpy()
        for draw in range(reps):
            cnt=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)))
            cluster_weight=cnt[cl]
            total=cluster_weight.sum()
            if not total:
                cold[draw]=np.nan;warm[draw]=np.nan
                continue
            cold[draw]=cluster_weight@unscaled/total
            warm[draw]=cold[draw]
            for j,(k,mat) in enumerate(zip(cols,costs)):
                index=lower(cnt@mat-cnt[:,None]*mat)
                diff=np.abs(ev[k].to_numpy()*GRID[index[cl]]-ev.target.to_numpy())
                warm[draw,3+j]=np.dot(cluster_weight,diff)/total
        for aa,bb in [("local","equal"),("distant","equal"),("local","distant"),
                      ("local_shrunk","equal"),("distant_shrunk","equal"),("local_shrunk","distant_shrunk")]:
            i,j=errcols.index(aa),errcols.index(bb)
            for kind,samples in [("fixed",cold),("refit",warm)]:
                low,high=np.nanquantile(samples[:,i]-samples[:,j],[.025,.975])
                tables.append((mode,kind,len(ev),ev.pair_id.nunique(),int((ev[aa]-ev.target).abs().lt((ev[bb]-ev.target).abs()).sum()),
                               aa,bb,observed[aa],observed[bb],observed[aa]-observed[bb],low,high))
    results=pd.DataFrame(tables,columns="DNA uncertainty genes matched_clusters wins rule comparator mae comparator_mae delta low high".split())
    put(results,"lens_comparisons.tsv")
    if outputs:put(pd.concat(outputs),"lens_gene_predictions.tsv")
    put(pd.DataFrame(rates,columns="DNA nominated rna_measured local_dna distant_dna common".split()),"lens_denominators.tsv")
    print(results.query("DNA=='ref_c' and uncertainty=='refit'").round(3).to_string(index=False),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--recount-rna",action="store_true",help="Recount the original RNA archives and check deposited specimen measurements.")
    main(parser.parse_args().recount_rna)
