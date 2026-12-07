"""Retrieve counts across the Tmem184b interval in nine E14.5 GSE155677 cortical libraries."""
import gzip
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import requests

root=Path(__file__).resolve().parent
def extract(sample):
    rows=[]
    with requests.get(sample.url,stream=True,timeout=(15,120)) as response:
        response.raise_for_status()
        with gzip.GzipFile(fileobj=response.raw) as stream:
            while chunk:=stream.read(2**22):
                if not chunk.endswith(b"\n"):chunk+=stream.readline()
                if b"chr15\t793" not in chunk:continue
                for m in re.finditer(rb"^chr15\t793[0-9]{5}\t[^\n]+",chunk,re.M):
                    chrom,start,end,percent,modified,unmodified=m[0].split()
                    pos=int(start)
                    if 79339000<=pos<=79389000:
                        n,k=int(modified)+int(unmodified),int(modified)
                        assert int(end)==pos+2 and n>0 and abs(int(percent)-100*k/n)<=1
                        rows.append(dict(gsm=sample.gsm,group=sample.group,rep=sample.rep,pos0=pos,modified=k,depth=n))
    assert rows and len({r["pos0"] for r in rows})==len(rows)
    print(sample.gsm,len(rows),flush=True)
    return rows

if __name__=="__main__":
    sources=pd.read_table(root/"trajectory_tmem184b_e145_sources.tsv")
    with ThreadPoolExecutor(5) as pool:
        out=[r for group in pool.map(extract,sources.itertuples()) for r in group]
    pd.DataFrame(out).to_csv(root/"trajectory_tmem184b_e145_cortical_counts.tsv.gz",sep="\t",index=False)
