"""Pool technical runs before estimating each Neurog2 intervention library's Tmem184b exon inclusion."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
def read(n):return pd.read_table(root/("trajectory_tmem184b_neurog2_"+n+".tsv"))
def summarize():
    j=read("junctions")
    assert len(j)==72 and j.run.nunique()==8 and j.groupby("gsm").run.nunique().eq(2).all()
    z=j.pivot_table(index=["gsm","anchor"],columns="junction",values="fragments",aggfunc="sum").reset_index()
    labels={"GSM5583710":"GFP","GSM5583711":"GFP","GSM5583717":"NGN2","GSM5583718":"NGN2"}
    z["group"]=z.gsm.map(labels)
    for s in ("left","right"):
        z[s+"_depth"]=z[s]+z.skip
        z[s+"_inclusion"]=100*z[s]/z[s+"_depth"].where(z[s+"_depth"]>0)
    z["inclusion"]=z[["left_inclusion","right_inclusion"]].mean(axis=1,skipna=False)
    z.to_csv(root/"trajectory_tmem184b_neurog2_library_scores.tsv",sep="\t",index=False)
    print(z.round(2).to_string(index=False))
if __name__=="__main__":summarize()
