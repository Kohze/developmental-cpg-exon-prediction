"""Map focal dyads to regulatory and gene intervals, then inspect independent cortical ATAC peaks."""
import gzip
import io
import json
import re
from pathlib import Path
import pandas as pd
import requests

root=Path(__file__).resolve().parent
sites={"loss":79342242,"gain":79354783}
tables={}
for track in ("cCREregistry","encodeCcreCombined","cpgIslandExt","ncbiRefSeq"):
    file=root/f"trajectory_tmem184b_regulatory_{track}.json"
    if not file.exists():
        r=requests.get("https://api.genome.ucsc.edu/getData/track",params=dict(genome="mm10",track=track,
                       chrom="chr15",start=79292000,end=79395000),timeout=45)
        r.raise_for_status()
        file.write_bytes(r.content)
    items=json.loads(file.read_text())[track]
    tables[track]=[(r.get("chromStart",r.get("txStart")),r.get("chromEnd",r.get("txEnd")),r["name"],
                    r.get("cCRE_class",r.get("description",r.get("name2","")))) for r in items]
for rep,gsm in enumerate(("GSM4710395","GSM4710396"),1):
    fn=f"{gsm}_scATAC_E14_rep{rep}_peaks.bed.gz"
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4710nnn/{gsm}/suppl/{fn}"
    region=root/f"trajectory_tmem184b_regulatory_{gsm}.tsv"
    if not region.exists():
        response=requests.get(url,timeout=60)
        response.raise_for_status()
        peaks=pd.read_table(io.BytesIO(response.content),compression="gzip",header=None)
        peaks=peaks[peaks[0].eq("chr15") & peaks[1].lt(79395000) & peaks[2].gt(79292000)]
        peaks.to_csv(region,sep="\t",header=False,index=False)
    peaks=pd.read_table(region,header=None)
    tables[gsm]=[(r[1],r[2],f"{r[0]}:{r[1]}-{r[2]}","cortical ATAC") for r in peaks.itertuples(index=False,name=None)]
gtf=root/"trajectory_tmem184b_regulatory_M21_genes.tsv"
if not gtf.exists():
    rows=[]
    with gzip.open(root.parent/"heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz","rt") as f:
        for line in f:
            if not line.startswith("chr15\t"):continue
            v=line.split("\t")
            if v[2]=="gene" and int(v[3])-1<79395000 and int(v[4])>79292000:
                rows.append(dict(start=int(v[3])-1,end=int(v[4]),gene=re.search(r'gene_name "([^"]+)',v[8])[1],strand=v[6]))
    pd.DataFrame(rows).to_csv(gtf,sep="\t",index=False)
tables["M21 genes"]=list(pd.read_table(gtf).itertuples(index=False,name=None))
out=[]
for site,pos in sites.items():
    for source,records in tables.items():
        for start,end,name,desc in records:
            gap=max(start-(pos+2),pos-end,0)
            out.append(dict(site=site,pos0=pos,source=source,start=start,end=end,name=name,description=desc,
                            overlap=bool(pos<end and pos+2>start),gap=gap))
d=pd.DataFrame(out)
d["nearest"]=d.gap.eq(d.groupby(["site","source"]).gap.transform("min"))
d.to_csv(root/"trajectory_tmem184b_regulatory_distances.tsv",sep="\t",index=False)
print(d[d.nearest][["site","source","name","gap","overlap","description"]].to_string(index=False,max_colwidth=55))
