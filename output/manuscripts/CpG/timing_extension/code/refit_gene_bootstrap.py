"""Paired bootstrap of genes, refitting both coefficients and excluding every copy of the scored gene."""
from itertools import product

import numpy as np
import pandas as pd

from shared_age_benchmark import KEY, OUT, SERIES


def gene_losses(rows, x, f, y, grid, score_mask=None):
    weight=1/rows.groupby(KEY).gene.transform("size")
    for n in (3,2,1):
        weight/=rows.groupby(KEY[:n])[KEY[n]].transform("nunique")
    genes,start=np.unique(rows.gene,return_index=True)
    assert rows.gene.is_monotonic_increasing and np.allclose(np.add.reduceat(weight.to_numpy(),start),1)
    if score_mask is not None:
        weight=weight*score_mask
    loss=np.empty((len(genes),len(grid)))
    for i in range(0,len(grid),64):
        a,b=grid[i:i+64].T
        residual=np.abs(x[:,None]*a+f[:,None]*b-y[:,None])*weight.to_numpy()[:,None]
        loss[:,i:i+len(a)]=np.add.reduceat(residual,start,axis=0)
    return loss


def refit(training, testing, counts):
    scored=np.empty(len(counts))
    for i in range(0,len(counts),16):
        c=counts[i:i+16]
        # A duplicated test gene contributes to scoring with its bootstrap multiplicity.
        # Its complete multiplicity is subtracted from the training objective.
        loss=(c@training)[:,None,:]-c[:,:,None]*training[None,:,:]
        best=(loss<=loss.min(axis=2,keepdims=True)+1e-10).argmax(axis=2)
        scored[i:i+len(c)]=(c*testing[np.arange(len(testing)),best]).sum(axis=1)/counts.sum(axis=1)[0]
    return scored


def main():
    rows=pd.read_table(OUT/"trajectory_prior_rna_rows.tsv.gz").merge(
        pd.read_table(OUT/"shared_age_contrasts.tsv"),on=KEY,validate="many_to_one").sort_values("gene")
    genes=rows.gene.nunique()
    rng=np.random.default_rng(20261208)
    counts=np.vstack([np.ones(genes,dtype=int),rng.multinomial(genes,np.full(genes,1/genes),size=2000)])
    step=np.arange(-20,21)/20
    grid=np.array(sorted(product(step,repeat=2),key=lambda ab:(sum(v*v for v in ab),abs(ab[1]),ab)))
    rna_only=grid[:,1]==0
    checks=pd.read_table(OUT/"shared_age_scores.tsv").set_index(["training","design"])
    results=[]
    for series,target in [SERIES,SERIES[::-1]]:
        x=(rows[series+"_middle"]-rows[series+"_early"]).to_numpy()
        y=(rows[series+"_late"]-rows[series+"_middle"]).to_numpy()
        external=(rows[target+"_late"]-rows[target+"_middle"]).to_numpy()
        feature=rows.local_pred_enc.to_numpy()
        offsets=[(j*rows[series+"_h1"]-i*rows[series+"_h0"]).to_numpy() for i,j in product([-1,1],repeat=2)]
        testing=gene_losses(rows,x,feature,external,grid)
        zero=counts@testing[:,(grid==0).all(axis=1)].ravel()/genes
        scored={}
        for design in ["mean","same","different"]:
            if design=="mean":
                training=gene_losses(rows,x,feature,y,grid)
            else:
                sign=-1 if design=="same" else 1
                training=np.mean([gene_losses(rows,x+v,feature,y+sign*v,grid) for v in offsets],axis=0)
            base=refit(training[:,rna_only],testing[:,rna_only],counts)
            full=refit(training,testing,counts)
            assert np.allclose([base[0],full[0]],checks.loc[(series,design),["rna","combined"]].astype(float))
            scored[design]=(base,full)
            for name,delta in [("RNA minus zero",base-zero),("combined minus RNA",full-base)]:
                lo,hi=np.quantile(delta[1:],[.025,.975])
                results.append([series,design,name,delta[0],lo,hi,len(counts)-1])
        delta=scored["different"][0]-scored["same"][0]
        lo,hi=np.quantile(delta[1:],[.025,.975])
        results.append([series,"different vs same","RNA difference",delta[0],lo,hi,len(counts)-1])
        blocked={key:np.zeros(len(counts)) for key in ["same","different","combined"]}
        all_genes=pd.Index(rows.gene.unique())
        for step in sorted(rows.step.unique()):
            keep=rows.step.sub(step).abs().to_numpy()>2
            fit_rows=rows[keep]
            gene_ids=all_genes.get_indexer(fit_rows.gene.unique())
            score=gene_losses(rows,x,feature,external,grid,score_mask=rows.step.eq(step))
            for design,sign in [("same",-1),("different",1)]:
                # Only RNA weights are needed for the same-specimen comparator.
                subgrid=np.ones(len(grid),dtype=bool) if design=="different" else rna_only
                matrix=np.zeros((genes,int(subgrid.sum())))
                matrix[gene_ids]=np.mean([gene_losses(fit_rows,(x+v)[keep],feature[keep],
                    (y+sign*v)[keep],grid[subgrid]) for v in offsets],axis=0)
                base_index=grid[subgrid,1]==0
                blocked[design]+=refit(matrix[:,base_index],score[:,rna_only],counts)
                if design=="different":
                    blocked["combined"]+=refit(matrix,score,counts)
        reference=pd.read_table(OUT/"shared_age_sensitivity.tsv").query("training==@series").set_index("test")
        for comparison,delta,key in [
                ("RNA difference",blocked["different"]-blocked["same"],"disjoint ages, RNA different minus same"),
                ("RNA minus zero",blocked["different"]-zero,"disjoint ages, RNA different minus zero"),
                ("combined minus RNA",blocked["combined"]-blocked["different"],"disjoint ages, combined minus RNA at different specimens")]:
            assert np.isclose(delta[0],reference.loc[key,"delta"])
            lo,hi=np.quantile(delta[1:],[.025,.975])
            results.append([series,"disjoint ages",comparison,delta[0],lo,hi,len(counts)-1])
    out=pd.DataFrame(results,columns="training design comparison estimate low high draws".split())
    out.to_csv(OUT/"benchmark_refit_intervals.tsv",sep="\t",index=False)
    print(out.round(3).to_string(index=False))


if __name__=="__main__":
    main()
