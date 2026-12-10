"""Check transported direction and sensitivity to individual lens specimen preparations."""
import numpy as np
import pandas as pd
from nominate import OUT,put
from lens_score import delta

def main():
    g=pd.read_table(OUT/"early_disjoint_pairs.tsv").set_index("gene_id")
    pred=pd.read_table(OUT/"lens_gene_predictions.tsv")
    dyads=pred.loc[pred.dna_measure=="dyad"].set_index("gene_id")
    pred=pred.loc[pred.dna_measure=="ref_c"].set_index("gene_id")
    common=pred.index.intersection(dyads.index)
    assert len(common)==len(pred)
    comparisons=[]
    for mode,measure in [("ref_c",pred),("dyad",dyads)]:
        measured=measure.loc[common]
        errors=measured[["local","distant","equal"]].sub(measured.target,axis=0).abs()
        errors["pair_id"]=measured.pair_id
        by_pair=errors.groupby("pair_id")
        sizes=by_pair.size().to_numpy()
        rng=np.random.default_rng(20261210)
        draws=rng.multinomial(len(sizes),np.full(len(sizes),1/len(sizes)),size=10000)
        group_sums=by_pair[["local","distant","equal"]].sum()
        for comparator in ["distant","equal"]:
            total=group_sums.local-group_sums[comparator]
            changes=(draws@total.to_numpy())/(draws@sizes)
            lo,hi=np.quantile(changes,[.025,.975])
            comparisons.append((mode,len(common),len(sizes),comparator,errors.local.mean(),
                                errors[comparator].mean(),total.sum()/len(common),lo,hi))
    put(pd.DataFrame(comparisons,columns="DNA genes pairs comparator local_mae comparator_mae difference low high".split()),"lens_common_sites.tsv")
    dna=pd.read_table(OUT/"lens_dna_observations.tsv.gz")
    rna=pd.read_table(OUT/"lens_rna_observations.tsv.gz")
    rna=rna.loc[rna.stage.isin(["E14.5","P0.5"])]
    # Keep the original three-DNA preparation panel. For leave-one-preparation-out,
    # require at least two measured preparations remaining in the affected cell.
    def estimates(v):
        x=v.groupby(["gene_id","tissue","stage"]).ref_c.agg(["mean","count"])
        z=x["mean"].where(x["count"]>=2).unstack(["tissue","stage"]).reindex(g.index)
        out={}
        for key,donor in [("local",g.index),("distant",g.partner)]:
            tissue=[]
            for tp in ["fiber","epithelium"]:
                h=z[tp,"P0.5"]-z[tp,"E14.5"]
                tissue.append(np.clip(g.rna_delta.to_numpy()*h.reindex(donor).to_numpy()/g.delta.reindex(donor).to_numpy(),-100,100))
            out[key]=tissue[0]-tissue[1]
        return pd.DataFrame(out,index=g.index).reindex(pred.index)
    stats=[]
    for mode,source,idcol in [("DNA",dna,"gsm"),("RNA",rna,"sample_acc")]:
        for id,part in source.groupby(idcol):
            left=source.loc[source[idcol]!=id]
            row=pred.copy()
            if mode=="DNA":row[["local","distant"]]=estimates(left)
            else:row["target"]=delta(left,"pct",2).reindex(row.index)
            row=row.dropna(subset=["local","distant","target"])
            for a,b in [("local","equal"),("local","distant"),("local_shrunk","equal")]:
                row["local_shrunk"]=row.local*row.local_weight
                d=(row[a]-row.target).abs()-(row[b]-row.target).abs()
                stats.append((mode,id,part.tissue.iloc[0],part.stage.iloc[0],len(d),a,b,d.mean()))
    put(pd.DataFrame(stats,columns="omitted_modality specimen tissue stage retained_genes rule comparator delta".split()),"lens_leave_one_specimen.tsv")
    direction=[]
    q=pred.copy()
    for k in ["local","distant"]:
        sign=np.sign(q[k])*np.sign(q.target)
        q[k+"_correct"]=(1+sign)/2
    cluster=q.groupby("pair_id")[["local_correct","distant_correct"]].sum()
    sizes=q.groupby("pair_id").size()
    rng=np.random.default_rng(20261209)
    draws=rng.multinomial(len(sizes),np.full(len(sizes),1/len(sizes)),size=10000)
    values=(draws@cluster.to_numpy())/(draws@sizes.to_numpy())[:,None]
    for i,k in enumerate(["local","distant"]):
        d=q[k+"_correct"].mean()
        lo,hi=np.quantile(values[:,i],[.025,.975])
        direction.append((k,len(q),int((q[k]*q.target>0).sum()),int((q[k]*q.target==0).sum()),d,lo,hi))
    put(pd.DataFrame(direction,columns="rule genes signed_wins ties agreement low high".split()),"lens_direction.tsv")
if __name__=="__main__":
    main()
