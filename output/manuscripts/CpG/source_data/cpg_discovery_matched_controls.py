"""Match local and unrelated features using methylomes from the discovery tissue only."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from all_switches_rna_catalogue import DEST,write_table
from daily_cross_tissue_discovery import prenatal,source

def main():
    f=pd.read_table(DEST/"daily_frozen_cpg_features.tsv",dtype={"positions":str,"signs":str})
    sites=f[["fid","chrom","positions","signs","discovery","first","last"]].copy()
    sites["positions"]=sites.positions.str.split(",")
    sites["signs"]=sites.signs.str.split(",")
    sites=sites.explode(["positions","signs"]).rename(columns={"positions":"pos0","signs":"sign"}).astype({"pos0":int,"sign":int})
    samples=prenatal("wgbs_manifest.tsv")
    def project(s):
        x=sites[sites.discovery.eq(s.tissue)&(sites["first"].eq(s.age)|sites["last"].eq(s.age))]
        if x.empty:return pd.DataFrame()
        chroms={ch:np.sort(sub.pos0.unique()) for ch,sub in x.groupby("chrom")}
        par,groups=source(s.file_accession,s.md5)
        ids=[i for i,c,d,a,b in groups if any(c<=ch<=d and np.searchsorted(ps,a)<np.searchsorted(ps,b,side="right") for ch,ps in chroms.items())]
        blocks=[]
        for i in ids:
            z=par.read_row_group(i).to_pandas()
            z=z[z.pos0.isin(x.pos0.values)&z.depth.ge(5)]
            if len(z):blocks.append(z)
        obs=x.merge(pd.concat(blocks),on=["chrom","pos0"],validate="many_to_one")
        obs["pct"]=obs.depth_times_pct/obs.depth
        obs["oriented"]=np.where(obs.sign.gt(0),obs.pct,100-obs.pct)
        return obs.assign(biosample=s.biosample,age=s.age)
    cache=DEST/"cpg_discovery_matching_specimens.tsv.gz"
    if not cache.exists():
        with ThreadPoolExecutor(3) as pool:
            obs=pd.concat(pool.map(project,samples.itertuples()),ignore_index=True)
        write_table(obs,cache.name)
    obs=pd.read_table(cache)
    required=sites.groupby("fid").size()*4
    assert obs.groupby("fid").size().reindex(required.index).eq(required).all()
    spec=obs.groupby(["fid","age","first","pos0"]).agg(raw=("pct","mean"),signal=("oriented","mean"),
                     spread=("pct",lambda x:x.max()-x.min()),depth=("depth","median")).reset_index()
    profile=spec.groupby("fid").agg(replicate_spread=("spread","mean"),coverage=("depth","median"))
    profile=profile.join(spec[spec.age.eq(spec["first"])].groupby("fid").agg(baseline=("raw","mean"),oriented=("signal","mean")))
    f=f.join(profile,on="fid",validate="one_to_one")
    write_table(f,"cpg_discovery_matching_profiles.tsv")
    keys=["discovery","first","last","assay","rna_sign","feature","region"]
    m=f.merge(f,on=keys,suffixes=("","_other"))
    m=m[m.chrom.ne(m.chrom_other)&m.gene.ne(m.gene_other)].copy()
    total=np.zeros(len(m))
    for col,caliper in [("weakest_discovery_delta",5),("weakest_discovery_gap",10),("replicate_spread",5),
                         ("baseline",10),("oriented",10),("coverage",np.log2(1.5))]:
        diff=abs(m[col]-m[col+"_other"]) if col!="coverage" else abs(np.log2(m[col]/m[col+"_other"]))
        m["dist_"+col]=diff
        total+=np.where(diff<=caliper,(diff/caliper)**2,np.inf)
    m["sum_scaled_squared_distance"]=total
    best=m[np.isfinite(total)].sort_values(["fid","sum_scaled_squared_distance","fid_other"]).drop_duplicates("fid")
    write_table(best,"cpg_discovery_depth_matched_pairs.tsv")

if __name__=="__main__":main()
