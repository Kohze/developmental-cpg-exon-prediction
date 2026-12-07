"""Audit the published peak accessibility and enhancer-gene tables around both Tmem184b-associated dyads."""
from pathlib import Path
import argparse
import hashlib
import pandas as pd
import requests
import openpyxl
root=Path(__file__).resolve().parent
def run(cache):
    cache.mkdir(parents=True,exist_ok=True)
    metadata=[];rows=[]
    for number in [6,7,8]:
        filename=f"41593_2021_1002_MOESM{number}_ESM.xlsx"
        url="https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41593-021-01002-4/MediaObjects/"+filename
        path=cache/filename
        if not path.exists():
            r=requests.get(url,timeout=90);r.raise_for_status();path.write_bytes(r.content)
        with path.open("rb") as f:digest=hashlib.file_digest(f,"sha256").hexdigest()
        book=openpyxl.load_workbook(path,read_only=True,data_only=True)
        for sheet in book:
            it=sheet.values;columns=next(it);total=0
            for values in it:
                total+=1
                r=dict(zip(columns,values))
                if number==7:
                    chrom,a,b=r["chrom_enh"],r["start_enh"],r["end_enh"]
                else:
                    coord=r["coordinates" if number==6 else "Enhancer"]
                    if not isinstance(coord,str) or not coord.startswith("chr15"):continue
                    import re
                    m=re.search(r"chr15[:-](\d+)[-:](\d+)",coord)
                    if not m:raise ValueError(coord)
                    chrom="chr15";a,b=map(int,m.groups())
                if chrom!="chr15":continue
                a,b=int(a),int(b)
                if a<79395000 and b>79292000:
                    rows.append(dict(supplement=number-1,sheet=sheet.title,start=a,end=b,**r))
            metadata.append(dict(supplement=number-1,sheet=sheet.title,rows=total,url=url,sha256=digest))
        book.close()
    d=pd.DataFrame(rows)
    d.to_csv(root/"trajectory_tmem184b_regulatory_published_region.tsv",sep="\t",index=False)
    pd.DataFrame(metadata).to_csv(root/"trajectory_tmem184b_regulatory_published_sources.tsv",sep="\t",index=False)
    for pos in [79342242,79354783]:
        g=d[d.supplement==5].copy()
        g["gap"]=pd.concat([g.start-(pos+2),pos-g.end],axis=1).max(axis=1).clip(lower=0)
        print(g.nsmallest(2,"gap")[["coordinates","nearestGene","gap","NSC_accessibility","IPC_accessibility","PN1_accessibility","PN2_accessibility"]].to_string(index=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,required=True)
    run(p.parse_args().cache)

