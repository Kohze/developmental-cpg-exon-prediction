"""Recount all RNA-nominated cassette events once in the external atlas."""
import argparse
import numpy as np
import pandas as pd
from nominate import OUT,ATLAS,ANNOT,recount,put

def main(all_events=False):
    if all_events:
        events=pd.read_table(ANNOT,usecols=["event","gene","chrom","strand","left_anchor","start","end","right_anchor"])
        events=events.loc[events.chrom.str.fullmatch(r"chr(?:[1-9]|1[0-9])") & events.gene.notna()].reset_index(drop=True)
    else:
        events=pd.read_table(OUT/"early_rna_nominees.tsv")
    meta=pd.read_table(ATLAS/"MD.gz",usecols=["rail_id","sample_acc","sample_title"])
    fields=meta.sample_title.str.extract(r"\.Mouse\.(\w+)\.(\d+\.5)\.(Male|Female)$")
    meta["organ"],meta["age"],meta["sex"]=fields[0],fields[1].astype(float),fields[2]
    keep=meta.organ.isin(["Brain","Cerebellum","Liver"]) & meta.age.between(10.5 if all_events else 11.5,16.5)
    meta=meta.loc[keep].copy()
    meta["tissue"]=meta.organ.map({"Brain":"forebrain","Cerebellum":"hindbrain","Liver":"liver"})
    manifest,counts=recount(events,ATLAS,meta)
    prefix="atlas_all" if all_events else "atlas"
    put(manifest,prefix+"_rna_specimens.tsv")
    np.savez_compressed(OUT / (prefix+"_route_counts.npz"),events=events.event.to_numpy(str),
                        samples=manifest.sample_acc.to_numpy(str),counts=counts)
    print("Atlas RNA genes, runs",len(events),len(manifest))

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--all",action="store_true")
    main(ap.parse_args().all)
