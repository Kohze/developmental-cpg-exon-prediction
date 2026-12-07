"""Project a frozen cassette panel onto two independent PRC2 perturbation series."""
from concurrent.futures import ThreadPoolExecutor
from gzip import GzipFile
from io import BytesIO
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.io import mmread

root=Path(__file__).resolve().parent
def get(path):
    base="https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/"
    response=requests.get(base+path,timeout=120)
    response.raise_for_status()
    return BytesIO(response.content)

def project(study,panel):
    prefix=f"{study[-2:]}/{study}"
    paths=[f"junctions/{prefix}/sra.junctions.{study}.ALL.{ext}.gz" for ext in ["ID","RR","MM"]]
    paths.append(f"metadata/{prefix}/sra.sra.{study}.MD.gz")
    with ThreadPoolExecutor(4) as pool:
        ids,edges,matrix,meta=pool.map(get,paths)
    runs=pd.read_table(ids,compression="gzip").merge(pd.read_table(meta,compression="gzip"),on="rail_id",validate="one_to_one",sort=False)
    loc=pd.read_table(edges,compression="gzip")
    with GzipFile(fileobj=matrix) as stream:
        counts=mmread(stream).tocsr()
    assert counts.shape==(len(loc),len(runs))
    output=panel[["event","gene"]].merge(runs[["rail_id","sample_acc","sample_title"]],how="cross")
    for side,anchor,inc,skip,match,partner in [
        ("left",panel.left_anchor+1,panel.start,panel.right_anchor,"start","end"),
        ("right",panel.right_anchor,panel.end+1,panel.left_anchor+1,"end","start")]:
        groups=loc.groupby(["chromosome","strand",match]).indices
        dest=loc[partner].to_numpy()
        total=[];included=[];skipped=[]
        for ch,st,edge,i,k in zip(panel.chrom,panel.strand,anchor,inc,skip):
            ix=np.asarray(groups.get((ch,st,edge),[]),dtype=int)
            for cols,target in [(ix,total),(ix[dest[ix]==i],included),(ix[dest[ix]==k],skipped)]:
                target.append(counts[cols].sum(axis=0).A1)
        for label,values in [("total",total),("inc",included),("skip",skipped)]:
            output[side+"_"+label]=np.concatenate(values)
    assert output.left_skip.equals(output.right_skip)
    if study=="SRP082325":
        return output.merge(runs[["rail_id","external_id","experiment_acc"]],on="rail_id",validate="many_to_one")
    if study=="SRP187461":
        manifest=root/"prc2_SRP187461_manifest.tsv"
        if not manifest.exists():manifest=root.parent/manifest.name
        output=output.merge(pd.read_table(manifest)[["rail_id","group"]],on="rail_id",validate="many_to_one")
    else:
        labels={"WT_SMARTSeq":"WT","Ezh1KO_Ezh2KO":"DKO","Ezh1KO_EZh2Y726D":"Y726D"}
        output["group"]=output.sample_title.str.extract("("+"|".join(labels)+")",expand=False).map(labels)
    fields=[f"{s}_{t}" for s in ["left","right"] for t in ["inc","skip","total"]]
    return output.dropna(subset=["group"]).groupby(["event","gene","group","sample_acc"],as_index=False)[fields].sum().assign(study=study)

if __name__=="__main__":
    panel=pd.read_table(root/"fn1_all_cassette_screen.tsv")
    result=pd.concat([project(study,panel) for study in ["SRP151926","SRP187461"]],ignore_index=True)
    old=pd.read_table(root/"fn1_all_cassette_grid_external.tsv")
    keys=["study","event","sample_acc"]
    ref=old.set_index(keys)
    cols=[side+"_"+field for side in ["left","right"] for field in ["inc","skip","total"]]
    np.testing.assert_array_equal(result.set_index(keys).loc[ref.index,cols],ref[cols])
    result.to_csv(root/"fn1_all_cassette_external_panel.tsv.gz",sep="\t",index=False)
    print(result.groupby("study").size())
