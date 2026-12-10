"""Recount annotated cassette routes and lock early RNA nominees."""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = next((p for p in OUT.parents if (p/"analysis/cpg_switches/annotated_events.tsv").is_file()),OUT.parents[2])
SRC = ROOT / "output/manuscripts/CpG/source_data"
SOURCE = ROOT / "analysis/tissue_switches/all_switches_dec01"
ANNOT = ROOT / "analysis/cpg_switches/annotated_events.tsv"
if (OUT/"annotated_routes.tsv.gz").is_file():
    ANNOT=OUT/"annotated_routes.tsv.gz"
ATLAS = ROOT / "analysis_cache/kidney_recount3_ERP108893"
TISSUES = ["forebrain", "hindbrain", "liver", "midbrain"]
EARLY, LATE = 11.5, 12.5
def put(df, name):
    df.to_csv(OUT / name, sep="\t", index=False)
def recount(event, files, meta):
    rr = pd.read_table(files / "RR.gz", usecols=["chromosome","strand","start","end"])
    ix = pd.MultiIndex.from_frame(rr[["chromosome","strand","start","end"]])
    assert ix.is_unique
    ranges = [(event.left_anchor + 1, event.start), (event.end + 1, event.right_anchor),
              (event.left_anchor + 1, event.right_anchor)]
    routes = np.column_stack([ix.get_indexer(pd.MultiIndex.from_arrays([event.chrom,event.strand,a,b])) + 1
                              for a,b in ranges])
    unique = np.unique(routes)
    inverse = np.full(len(rr) + 1, -1, np.int32)
    inverse[unique] = np.arange(len(unique))
    ids = pd.read_table(files / "ID.gz")
    probe = ids.merge(meta, on="rail_id",validate="one_to_one")
    assert len(probe)==len(meta) and probe.sample_acc.is_unique
    cols = ids.set_index("rail_id").index.get_indexer(probe.rail_id)
    cnt = np.zeros((len(unique),len(ids)),np.int32)
    with gzip.open(files / "MM.gz","rt") as stream:
        line = stream.readline()
        while line.startswith("%"):
            line=stream.readline()
        nrow,ncol,nnz = map(int,line.split())
        assert nrow == len(rr) and ncol == len(ids)
        seen=0
        for ch in pd.read_csv(stream,sep=r"\s+",header=None,names=["edge","col","depth"],dtype=np.int32,chunksize=600000):
            pos = inverse[ch.edge.to_numpy()]
            mask = pos>=0
            np.add.at(cnt,(pos[mask],ch.col.to_numpy()[mask]-1),ch.depth.to_numpy()[mask])
            seen += len(ch)
        assert seen==nnz
    # Missing route ID maps to zero, which is never a matrix entry.
    arr=cnt[inverse[routes]][:,:,cols]
    return probe, arr

def main():
    fields = ["event","gene_id","gene","chrom","strand","left_anchor","start","end","right_anchor"]
    events=pd.read_table(ANNOT,usecols=fields)
    events=events.loc[events.chrom.str.fullmatch(r"chr(?:[1-9]|1[0-9])") & events.gene.notna()].reset_index(drop=True)
    assert events.event.is_unique
    if (OUT/"raw/MM.gz").is_file():
        if (OUT/"fetal_rna_specimens.tsv").is_file():
            meta=pd.read_table(OUT/"fetal_rna_specimens.tsv",usecols=["rail_id","sample_acc","tissue","stage","age"])
        else:
            meta=pd.read_table(SRC/"external_all_stage_counts.tsv.gz",
                               usecols=["rail_id","sample_acc","tissue","stage"]).drop_duplicates()
            meta=meta.loc[meta.tissue.isin(TISSUES) & meta.stage.str.startswith("E")].copy()
            meta["age"]=meta.stage.str[1:].astype(float)
        manifest, counts=recount(events,OUT / "raw",meta)
        put(manifest,"fetal_rna_specimens.tsv")
        np.savez_compressed(OUT / "fetal_route_counts.npz",events=events.event.to_numpy(str),
                            samples=manifest.sample_acc.to_numpy(str),counts=counts)
    else:
        manifest=pd.read_table(OUT/"fetal_rna_specimens.tsv")
        with np.load(OUT/"fetal_route_counts.npz") as data:
            np.testing.assert_array_equal(events.event,data["events"])
            np.testing.assert_array_equal(manifest.sample_acc,data["samples"])
            counts=data["counts"]
    left,right,skip=counts.transpose(1,0,2)
    a,b=left+skip,right+skip
    valid=(a>=20)&(b>=20)
    psi=np.stack([100.*left/np.maximum(a,1),100.*right/np.maximum(b,1)])
    layers=[]; denominator=[]
    for tissue in TISSUES:
        indexes=[manifest.index[(manifest.tissue==tissue)&(manifest.age==age)] for age in (EARLY,LATE)]
        assert [len(v) for v in indexes]==[2,2]
        old,new=(psi[:,:,i] for i in indexes)
        change=new.mean(axis=2)-old.mean(axis=2)
        gap=np.where(change>=0,new.min(axis=2)-old.max(axis=2),old.min(axis=2)-new.max(axis=2))
        keep=valid[:,np.concatenate(indexes)].all(axis=1)
        sig=keep&(change[0]*change[1]>0)&(np.abs(change).min(axis=0)>=10)&(gap.min(axis=0)>=5)
        layer=events.loc[sig].copy()
        layer["discovery"]=tissue
        layer["strength"]=np.abs(change).min(axis=0)[sig]
        layer["rna_delta"]=change.mean(axis=0)[sig]
        layer["left_delta"],layer["right_delta"]=change[:,sig]
        layer["min_gap"]=gap.min(axis=0)[sig]
        layers.append(layer)
        denominator.append((tissue,len(events),int(keep.sum()),int(sig.sum())))
    nominees=pd.concat(layers).sort_values(["strength","event","discovery"],ascending=[False,True,True])
    kept=nominees.drop_duplicates("gene_id").copy()
    coords=pd.read_table(OUT/"event_gene_limits.tsv.gz" if (OUT/"event_gene_limits.tsv.gz").exists() else SOURCE/"gene_coordinates.tsv.gz")
    kept=kept.merge(coords[["gene_id","gene_start0","gene_end0"]],on="gene_id",validate="one_to_one")
    assert len(kept)==nominees.gene_id.nunique()
    put(pd.DataFrame(denominator,columns=["tissue","annotated_autosomal","passing_depth","passing_change"]),"rna_denominator.tsv")
    put(kept,"early_rna_nominees.tsv")
    print("Annotation autosomal cassettes, switching event/tissues, unique candidate genes",len(events),len(nominees),len(kept))
    print(pd.DataFrame(denominator).to_string(index=False))

if __name__ == "__main__":
    main()
