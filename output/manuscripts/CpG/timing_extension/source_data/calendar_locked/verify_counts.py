"""Verify exact route counts in both independent extractions against archived specimen rows."""
from nominate import OUT,ROOT,SRC,put
import numpy as np
import pandas as pd

def main():
    summary=[]
    for kind,ref,columns in [
            ("fetal",SRC/"external_all_stage_counts.tsv.gz",["left_inc","right_inc","left_skip"]),
            ("atlas_all",SRC.parent/"timing_extension/source_data/organ_atlas_specimens.tsv.gz",["left_inc","right_inc","bypass"])]:
        original=pd.read_table(ref,usecols=["event","sample_acc",*columns])
        with np.load(OUT/(kind+"_route_counts.npz")) as data:
            mask=original.event.isin(data["events"]) & original.sample_acc.isin(data["samples"])
            sub=original.loc[mask]
            i=pd.Index(data["events"]).get_indexer(sub.event)
            j=pd.Index(data["samples"]).get_indexer(sub.sample_acc)
            values=data["counts"][i,:,j]
            np.testing.assert_array_equal(values,sub[columns].to_numpy())
            summary.append((kind,len(sub),sub.event.nunique(),sub.sample_acc.nunique(),int(values.sum()),"exact"))
    put(pd.DataFrame(summary,columns="series event_samples events specimens route_counts match".split()),"route_count_check.tsv")
    print(summary)
if __name__=="__main__":
    main()
