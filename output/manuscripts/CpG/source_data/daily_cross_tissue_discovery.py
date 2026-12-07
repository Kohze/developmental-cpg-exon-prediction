"""Screen every mapped cassette for a one-day change, then freeze DNA features in one tissue."""
from functools import lru_cache
import argparse
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from all_switches_rna_catalogue import DEST, PREV, write_table
from all_switches_leader_cpg_transfer import junction_specimens, nominate


def prenatal(name):
    m = pd.read_table(DEST / name)
    m = m[m.stage.str.startswith("embryonic")].copy()
    m["age"] = m.stage.str.split().str[1].astype(float)
    return m


def adjacent(stages, keys):
    before = stages.rename(columns={"age": "first"})
    after = stages.rename(columns={"age": "last"})
    before["last"] = before["first"] + 1
    return before.merge(after, on=keys + ["last"], suffixes=("_a", "_b"), validate="one_to_one")


def rna_screen():
    m = prenatal("rna_manifest.tsv")
    j = junction_specimens().merge(m, on="biosample", validate="many_to_one")
    for edge in ["left","right"]:
        inc = j[edge+"_inclusion"]
        total = inc+j.skipping
        j[edge] = (100*inc/total).where(total>=20)
    keys = ["assay","tissue","event"]
    grouped = j.groupby(keys+["age"], sort=False)
    stages = grouped.agg(n=("biosample","nunique"), samples=("biosample",lambda x: ",".join(sorted(x))),
                         left=("left","mean"),right=("right","mean"),lmin=("left","min"),lmax=("left","max"),
                         rmin=("right","min"),rmax=("right","max"),nl=("left","count"),nr=("right","count"))
    stages = stages.query("n==2 and nl==2 and nr==2").reset_index()
    intervals = adjacent(stages, keys)
    for edge,p in [("left","l"),("right","r")]:
        delta = intervals[edge+"_b"]-intervals[edge+"_a"]
        intervals[edge+"_delta"] = delta
        intervals[edge+"_gap"] = np.where(delta>0,intervals[p+"min_b"]-intervals[p+"max_a"],
                                         intervals[p+"min_a"]-intervals[p+"max_b"])
    intervals["strength"] = intervals[["left_delta","right_delta"]].abs().min(axis=1)
    intervals["switch"] = ((intervals.left_delta*intervals.right_delta>0) & (intervals.strength>=10)
                           & (intervals[["left_gap","right_gap"]].min(axis=1)>=5))
    intervals["stable"] = intervals[["left_delta","right_delta"]].abs().max(axis=1)<=5
    intervals["gene_id"] = intervals.event.str.split(":").str[0]
    coords = pd.read_table(DEST/"gene_coordinates.tsv.gz")
    intervals = intervals.merge(coords,on="gene_id",validate="many_to_one")
    write_table(intervals,"daily_all_junction_intervals.tsv.gz")
    dna = prenatal("wgbs_manifest.tsv")
    eligible = dna.groupby(["tissue","age"]).size().rename("n").reset_index().query("n==2")
    eligible = adjacent(eligible,["tissue"])[["tissue","first","last"]]
    discovery = intervals[intervals.switch].merge(eligible,on=["tissue","first","last"])
    discovery = discovery.sort_values(["event","strength","tissue","first","assay"],ascending=[True,False,True,True,True])
    discovery = discovery.drop_duplicates("event")
    write_table(discovery,"daily_one_discovery_per_event.tsv")
    print("Eligible intervals, switching intervals, discovery events:",len(intervals),intervals.switch.sum(),len(discovery),flush=True)


@lru_cache(maxsize=32)
def source(accession, md5):
    data = pq.ParquetFile(DEST/"wgbs_dyads"/(accession+"_"+md5+".parquet"))
    groups = []
    for i in range(data.num_row_groups):
        rg = data.metadata.row_group(i)
        c,p = [rg.column(k).statistics for k in (0,1)]
        groups.append((i,c.min,c.max,p.min,p.max))
    return data,groups


def values(sample,chrom,lo,hi):
    data,groups = source(sample.file_accession,sample.md5)
    ids = [i for i,c,d,a,b in groups if c<=chrom<=d and a<=hi and b>=lo]
    z = data.read_row_groups(ids).to_pandas()
    z = z[z.chrom.eq(chrom)&z.pos0.between(lo,hi)&z.depth.ge(5)].copy()
    z["pct"] = z.depth_times_pct/z.depth
    return z.assign(biosample=sample.biosample,tissue=sample.tissue,age=sample.age)


def select_features():
    discovery = pd.read_table(DEST/"daily_one_discovery_per_event.tsv")
    dna = prenatal("wgbs_manifest.tsv")
    out = []
    for (tissue,a,b),block in discovery.groupby(["tissue","first","last"]):
        samples = dna[dna.tissue.eq(tissue)&dna.age.isin([a,b])]
        for g in block.itertuples():
            obs = pd.concat([values(s,g.chrom,g.gene_start0-50000,g.gene_end0+49998) for s in samples.itertuples()])
            rows = nominate(obs,g,a,b,tissue)
            for r in rows:
                r.update(event=g.event,assay=g.assay,rna_sign=int(np.sign(g.left_delta)))
            out.extend(rows)
    features = pd.DataFrame(out)
    features["fid"] = np.arange(len(features))
    write_table(features,"daily_frozen_cpg_features.tsv")
    print("Frozen features",len(features),flush=True)


def transfer():
    dna = prenatal("wgbs_manifest.tsv")
    features = pd.read_table(DEST/"daily_frozen_cpg_features.tsv",dtype={"positions":str,"signs":str})
    sites = features[["fid","chrom","positions","signs"]].copy()
    for col in ["positions","signs"]:
        sites[col] = sites[col].str.split(",")
    sites = sites.explode(["positions","signs"]).rename(columns={"positions":"pos0","signs":"sign"}).astype({"pos0":int,"sign":int})
    expected = sites.groupby("fid").size()
    panel = {}
    for chrom,block in sites.groupby("chrom"):
        panel[chrom] = np.unique(block.pos0)
    all_samples = []
    for s in dna.itertuples():
        data,groups = source(s.file_accession,s.md5)
        ids = []
        for i,c,d,a,b in groups:
            if any(c<=ch<=d and np.searchsorted(ps,a)<np.searchsorted(ps,b,side="right") for ch,ps in panel.items()):
                ids.append(i)
        x = data.read_row_groups(ids).to_pandas()
        x = x[x.pos0.isin(sites.pos0.unique()) & x.depth.ge(5)]
        x = sites.merge(x,on=["chrom","pos0"],validate="many_to_one")
        pct = x.depth_times_pct/x.depth
        x["score"] = np.where(x.sign>0,pct,100-pct)
        agg = x.groupby("fid").score.agg(["mean","count"])
        agg = agg[agg["count"].eq(expected.reindex(agg.index))].reset_index()
        all_samples.append(agg.assign(tissue=s.tissue,age=s.age,biosample=s.biosample,flags=s.experiment_flags))
    obs = pd.concat(all_samples,ignore_index=True)
    write_table(obs,"daily_frozen_cpg_specimens.tsv.gz")
    stage = obs.groupby(["fid","tissue","age"]).agg(avg=("mean","mean"),low=("mean","min"),high=("mean","max"),
                n=("mean","size"),dna_samples=("biosample",lambda x:",".join(sorted(x))),
                flags=("flags",lambda x:"|".join(sorted(set(x.dropna().astype(str)))))).reset_index().query("n==2")
    iv = adjacent(stage,["fid","tissue"])
    iv["dna_delta"] = iv.avg_b-iv.avg_a
    iv["dna_gap"] = np.where(iv.dna_delta>0,iv.low_b-iv.high_a,iv.low_a-iv.high_b)
    f = features.rename(columns={"first":"discovery_first","last":"discovery_last"})
    iv = iv.merge(f,on="fid",validate="many_to_one")
    rna = pd.read_table(DEST/"daily_all_junction_intervals.tsv.gz")
    cols = ["assay","event","tissue","first","last","samples_a","samples_b","left_delta","right_delta","switch","stable"]
    test = iv.merge(rna[cols],on=cols[:5],validate="many_to_one")
    test["same_specimens"] = test.samples_a.eq(test.dna_samples_a)&test.samples_b.eq(test.dna_samples_b)
    test["rna_repeats"] = test.switch & (np.sign(test.left_delta)==test.rna_sign)
    test["dna_repeats"] = (test.dna_delta>=15)&(test.dna_gap>=5)
    test["dna_stable"] = test.dna_delta.abs()<=5
    write_table(test,"daily_frozen_cpg_transfer_tests.tsv.gz")
    print("Transfer tests",len(test),flush=True)


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step",choices=["rna","select","transfer","all"])
    step = ap.parse_args().step
    for name,fn in [("rna",rna_screen),("select",select_features),("transfer",transfer)]:
        if step in [name,"all"]:
            fn()
