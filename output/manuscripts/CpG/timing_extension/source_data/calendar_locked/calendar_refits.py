"""Recalibrate both model coefficients in matched-pair resamples before scoring."""
import numpy as np
import pandas as pd
from forecast import OUT,GRID,RNA,fit,put

def main(reps=2000):
    allrows=pd.read_table(OUT/"calendar_contrasts.tsv.gz")
    pred=pd.read_table(OUT/"calendar_predictions.tsv.gz")
    paired=pd.read_table(OUT/"early_disjoint_pairs.tsv")
    ww=pd.read_table(OUT/"calendar_weights.tsv")
    ids=pd.Index(sorted(paired.pair_id.unique()))
    rng=np.random.default_rng(20261209)
    counts=np.vstack([np.ones(len(ids),int),rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=reps)])
    output=[];attributions=[]
    for timing in ["lag","current"]:
        loc,dist=timing+"_local",timing+"_dist"
        use=allrows.dropna(subset=["prior",loc,dist])
        scored=pred.loc[pred.timing.eq(timing)&pred.training.eq("past")&pred.stable].copy()
        scored=scored.reset_index(drop=True)
        pidx=ids.get_indexer(scored.pair_id)
        # Retain row weights across both scoring ages; cluster may contain one or two scored genes.
        score_w=(1/scored.groupby(["gene_id","tissue_pair"]).gene_id.transform("size")
                 /scored.groupby("gene_id").tissue_pair.transform("nunique")).to_numpy()
        den=counts @ np.bincount(pidx,weights=score_w,minlength=len(ids))
        total={k:np.zeros(len(counts)) for k in ["equal","unscaled","rna","local","distant","DNA portion","RNA portion"]}
        for age,g in scored.groupby("start"):
            train=use.loc[use.start+1<=age].dropna(subset=["ha","hb","fetal_y"])
            zids=ids.get_indexer(g.pair_id)
            clusters=np.unique(zids)
            pwhere=pd.Index(clusters).get_indexer(zids)
            x,y=g.prior.to_numpy(),g.atlas_y.to_numpy()
            rw=score_w[g.index]
            row_weights=counts[:,zids]*rw
            total["equal"]+=row_weights@np.abs(y)
            total["unscaled"]+=row_weights@np.abs(y-x)
            for name,col in [("local",loc),("distant",dist)]:
                got,m=fit(train,[],col,return_cost=True)
                mat=np.zeros((len(ids),len(GRID)))
                mat[ids.get_indexer(got)]=m
                totals=counts@mat
                z=g[col].to_numpy()
                for j,ct in enumerate(counts):
                    loss=totals[j]-ct[clusters,None]*mat[clusters]
                    grid=(loss<=loss.min(axis=1,keepdims=True)+1e-10).argmax(axis=1)[pwhere]
                    joint=x*GRID[grid,0]+z*GRID[grid,1]
                    lerr=np.abs(y-joint)
                    total[name][j]+=np.dot(row_weights[j],lerr)
                    if name=="distant":continue
                    base_loss=loss[:,RNA]
                    baseline=RNA[(base_loss<=base_loss.min(axis=1,keepdims=True)+1e-10).argmax(axis=1)][pwhere]
                    old=x*GRID[baseline,0]
                    new=x*GRID[grid,0]
                    dna=z*GRID[grid,1]
                    base_err=np.abs(y-old)
                    dna_component=(np.abs(y-old-dna)-base_err+lerr-np.abs(y-new))/2
                    total["rna"][j]+=np.dot(row_weights[j],base_err)
                    total["DNA portion"][j]+=np.dot(row_weights[j],dna_component)
                    total["RNA portion"][j]+=np.dot(row_weights[j],lerr-base_err-dna_component)
                    if j==0:
                        np.testing.assert_allclose(joint,g.local,atol=1e-10)
                        np.testing.assert_allclose(old,g.rna,atol=1e-10)
        total={k:v/den for k,v in total.items()}
        for a,b in [("rna","equal"),("local","rna"),("distant","rna"),("local","distant"),("local","equal"),
                    ("unscaled","equal"),("local","unscaled")]:
            delta=total[a]-total[b]
            output.append((timing,len(scored),scored.gene_id.nunique(),scored.pair_id.nunique(),a,b,total[a][0],total[b][0],
                           delta[0],*np.quantile(delta[1:],[.025,.975]),reps))
        for part in ["DNA portion","RNA portion"]:
            delta=total[part]
            attributions.append((timing,part,delta[0],*np.quantile(delta[1:],[.025,.975]),reps))
        np.testing.assert_allclose(total["DNA portion"]+total["RNA portion"],total["local"]-total["rna"],atol=1e-12)
    df=pd.DataFrame(output,columns="timing contrasts genes matched_clusters rule comparator mae comparator_mae delta low high refits".split())
    put(df,"calendar_refits.tsv")
    put(pd.DataFrame(attributions,columns="timing component delta low high refits".split()),"calendar_attribution.tsv")
    print(df.round(3).to_string(index=False),flush=True)

if __name__=="__main__":
    main()
