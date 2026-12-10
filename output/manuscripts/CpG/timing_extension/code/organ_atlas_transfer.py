"""Score the existing frozen fits against a separate mouse organogenesis project.

The primary transfer uses ENCODE earlier RNA and ENCODE target-interval CpGs
for every rule. Only the scored RNA target comes from ERP108893. No atlas RNA
is used for nomination, scaling or fitting. Exact endpoints and at least two
specimens with 20 direct-route reads at both anchors are required. We also score all intervals with stable
dissections, and report tissue-pair and age restrictions separately.
"""
import argparse
import gzip
import hashlib
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from shared_age_benchmark import KEY, OUT, SRC, gene_mean, rolling_coefficients


def extract(raw):
    features=pd.read_table(OUT/"trajectory_prior_rna_rows.tsv.gz")
    panel=pd.read_table(SRC/"external_all_stage_counts.tsv.gz",
                        usecols=["event","chrom","strand","left_anchor","start","end","right_anchor"]).drop_duplicates()
    panel=panel.loc[panel.event.isin(features.event.unique())]
    assert panel.event.is_unique and len(panel)==features.event.nunique()
    runs=pd.read_table(raw/"ID.gz").merge(pd.read_table(raw/"MD.gz"),on="rail_id",validate="one_to_one",sort=False)
    nfiles=len(runs)
    m=runs.sample_title.str.extract(r"\.Mouse\.(\w+)\.([^.]+(?:\.5)?)\.(?:Male|Female)$")
    runs["organ"]=m[0];runs["stage"]=m[1];runs["column"]=np.arange(1,len(runs)+1)
    runs=runs.loc[runs.organ.isin(["Brain","Cerebellum","Liver"]) & runs.stage.isin(
        [f"{i}.5" for i in range(10,17)]+["0dpb"])].copy()
    assert runs.sample_acc.is_unique
    rr=pd.read_table(raw/"RR.gz",usecols=["chromosome","strand","start","end"])
    keys=pd.MultiIndex.from_frame(rr[["chromosome","strand","start","end"]])
    assert keys.is_unique
    edges={}
    for r in panel.itertuples():
        ids=[(r.left_anchor+1,r.start),(r.end+1,r.right_anchor),(r.left_anchor+1,r.right_anchor)]
        edges[r.event]=keys.get_indexer([(r.chrom,r.strand,i,j) for i,j in ids])+1
    select=np.unique(np.concatenate(list(edges.values())))
    rowpos=np.full(len(rr)+1,-1,dtype=int);rowpos[select]=np.arange(len(select))
    depth=np.zeros((len(select),nfiles),dtype=np.int64)
    with gzip.open(raw/"MM.gz","rt") as f:
        line=f.readline()
        while line.startswith("%"):line=f.readline()
        nr,nc,entries=map(int,line.split())
        assert (nr,nc)==(len(rr),depth.shape[1])
        seen=0
        for chunk in pd.read_csv(f,sep=r"\s+",header=None,names=["edge","col","n"],chunksize=1000000):
            seen+=len(chunk)
            pos=rowpos[chunk.edge.to_numpy()]
            keep=pos>=0
            np.add.at(depth,(pos[keep],chunk.col.to_numpy()[keep]-1),chunk.n.to_numpy()[keep])
        assert seen==entries
    samples=[]
    for event,idx in edges.items():
        values=[np.zeros(len(runs),dtype=int) if k==0 else depth[rowpos[k],runs.column-1] for k in idx]
        samples.append(runs[["rail_id","external_id","sample_acc","organ","stage"]].assign(
            event=event,left_inc=values[0],right_inc=values[1],bypass=values[2]))
    pd.concat(samples).to_csv(OUT/"organ_atlas_specimens.tsv.gz",sep="\t",index=False)
    hashes=[]
    base="https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/"
    for suffix in ["ID","MD","RR","MM"]:
        f=raw/(suffix+".gz")
        key=("metadata/93/ERP108893/sra.sra.ERP108893.MD.gz" if suffix=="MD" else
             "junctions/93/ERP108893/sra.junctions.ERP108893.ALL."+suffix+".gz")
        with f.open("rb") as stream:hashes.append([suffix,base+key,f.stat().st_size,hashlib.file_digest(stream,"sha256").hexdigest()])
    pd.DataFrame(hashes,columns=["input","url","bytes","sha256"]).to_csv(OUT/"organ_atlas_inputs.tsv",sep="\t",index=False)


def blocked_errors(scored):
    base=pd.read_table(OUT/"trajectory_prior_rna_rows.tsv.gz").merge(
        pd.read_table(OUT/"shared_age_contrasts.tsv"),on=KEY,validate="many_to_one")
    pred=base.ENCODE_middle-base.ENCODE_early
    response=base.ENCODE_late-base.ENCODE_middle
    results=[]
    for step,sel in scored.groupby("step"):
        fit=base.step.sub(step).abs()>2
        x=pred[fit];y=response[fit];other=base[fit]
        losses=sel[KEY].assign(zero=sel.atlas_target.abs())
        for design,sign in [("same",-1),("different",1)]:
            assignments=[]
            for i,j in product([-1,1],repeat=2):
                offset=j*other.ENCODE_h1-i*other.ENCODE_h0
                assignments.append(other.assign(prior=x+offset,observed_enc=y+sign*offset))
            train=pd.concat(assignments,ignore_index=True)
            for rule,local in [("rna",False),("combined",True)]:
                w=rolling_coefficients(train,sorted(sel.gene.unique()),20,local)
                estimate=sel.prior*sel.gene.map(w.rna)+sel.local_pred_enc*sel.gene.map(w.local)
                losses[design+"_"+rule]=(estimate-sel.atlas_target).abs()
        results.append(losses)
    return pd.concat(results).sort_index()


def score():
    specimens=pd.read_table(OUT/"organ_atlas_specimens.tsv.gz")
    n1=specimens.left_inc+specimens.bypass
    n2=specimens.right_inc+specimens.bypass
    specimens["usage"]=50*(specimens.left_inc/n1.where(n1>0)+specimens.right_inc/n2.where(n2>0))
    eligible=specimens.loc[(n1>=20)&(n2>=20)]
    levels=eligible.groupby(["event","organ","stage"]).usage.agg(["count","mean"])
    levels=levels.loc[levels["count"]>=2,"mean"]
    stages=[f"{i}.5" for i in range(10,17)]+["0dpb"]
    organs={"forebrain":"Brain","hindbrain":"Cerebellum","liver":"Liver"}
    rows=pd.read_table(OUT/"trajectory_prior_rna_rows.tsv.gz")
    eligible_pair=rows.pair.str.split(" / ").map(lambda pair:all(k in organs for k in pair))
    rows=rows.loc[eligible_pair].copy()
    eligible_count=rows[KEY].drop_duplicates().shape[0]
    a,b=rows.pair.str.split(" / ",expand=True).values.T
    def usage(tissue,offset):
        ids=[(e,organs[t],stages[s+offset]) for e,t,s in zip(rows.event,tissue,rows.step)]
        return levels.reindex(ids).to_numpy()
    rows["atlas_target"]=(usage(b,1)-usage(b,0))-(usage(a,1)-usage(a,0))
    rows=rows.dropna(subset=["atlas_target"]).copy()
    weights=pd.read_table(OUT/"shared_age_weights.tsv").query("training=='ENCODE'")
    blocked=blocked_errors(rows)
    reports=[];errors=[]
    is_brain=rows.pair.eq("forebrain / hindbrain")
    switches=(rows.pair.str.contains("forebrain")&rows.step.eq(2))|(rows.pair.str.contains("hindbrain")&rows.step.eq(5))
    panels=[(rows.index==rows.index,"all mapped"),
            (~switches,"no change in atlas dissection at target endpoints"),
            (rows.pair.eq("forebrain / liver") & rows.step.between(3,5),"stable hemispheres-liver"),
            (is_brain & rows.step.isin([3,4]),"hemispheres-prepontine hindbrain"),
            *((rows.pair.eq(pair),pair) for pair in sorted(rows.pair.unique()))]
    for mask,panel in panels:
        sel=rows.loc[mask].copy()
        loss=sel[KEY].assign(zero=sel.atlas_target.abs())
        for (design,rule),w in weights.groupby(["design","rule"]):
            w=w.set_index("gene")
            pred=sel.prior*sel.gene.map(w.rna)+sel.local_pred_enc*sel.gene.map(w.local)
            assert pred.notna().all()
            loss[design+"_"+rule]=(pred-sel.atlas_target).abs()
        for k in ["same_rna","different_rna","different_combined"]:
            loss["blocked_"+k]=blocked.loc[sel.index,k]
        g=gene_mean(loss)
        errors.append(g.reset_index().assign(panel=panel))
        rng=np.random.default_rng(20261210)
        draws=rng.integers(len(g),size=(10000,len(g)))
        for label,delta in [("separate minus reuse",g.different_rna-g.same_rna),
                            ("separate minus equal",g.different_rna-g.zero),
                            ("CpG increment",g.different_combined-g.different_rna),
                            ("mean-fit CpG increment",g.mean_combined-g.mean_rna),
                            ("disjoint ages, separate minus reuse",g.blocked_different_rna-g.blocked_same_rna),
                            ("disjoint ages, separate minus equal",g.blocked_different_rna-g.zero),
                            ("disjoint ages, CpG increment",g.blocked_different_combined-g.blocked_different_rna)]:
            low,high=np.quantile(delta.to_numpy()[draws].mean(axis=1),[.025,.975]) if len(g)>1 else (np.nan,np.nan)
            separate = g.blocked_different_rna if label.startswith("disjoint ages,") else g.different_rna
            reports.append([panel,label,len(g),sel.event.nunique(),len(sel[KEY].drop_duplicates()),g.zero.mean(),separate.mean(),delta.mean(),low,high])
    pd.concat(errors).to_csv(OUT/"organ_atlas_gene_errors.tsv",sep="\t",index=False)
    contrasts=rows[KEY+["atlas_target","observed_enc","observed_ext","prior"]].drop_duplicates()
    assert not contrasts.duplicated(KEY).any()
    contrasts.to_csv(OUT/"organ_atlas_contrasts.tsv",sep="\t",index=False)
    result=pd.DataFrame(reports,columns="panel comparison genes exons contrasts equal_mae separate_mae difference low high".split())
    result.to_csv(OUT/"organ_atlas_transfer.tsv",sep="\t",index=False)
    print("Originally eligible comparisons with mappable tissues",eligible_count)
    print(result.round(3).to_string(index=False))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--extract",type=Path,help="Directory containing the four original recount3 ERP108893 archives")
    args=cli.parse_args()
    if args.extract:extract(args.extract)
    score()
