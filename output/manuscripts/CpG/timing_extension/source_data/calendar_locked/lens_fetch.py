from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse,hashlib,re
import pandas as pd
import requests
from nominate import OUT,put

RAW=OUT/"lens_raw"
BASE="https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/"
def download(url,target):
    if not target.is_file():
        tmp=target.with_suffix(".partial")
        with requests.get(url,stream=True,timeout=90) as r:
            r.raise_for_status()
            with tmp.open("wb") as w:
                for block in r.iter_content(2**20):w.write(block)
            if "Content-Length" in r.headers:assert tmp.stat().st_size==int(r.headers["Content-Length"])
        tmp.replace(target)
    with target.open("rb") as h:
        return target.stat().st_size,hashlib.file_digest(h,"sha256").hexdigest()

def metadata(id):
    r=requests.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",params={"acc":id,"targ":"self","form":"text","view":"full"},timeout=30)
    r.raise_for_status()
    return r.text.replace("\r","")

def dna(id):
    info=metadata(id)
    title=re.search(r"^!Sample_title = (.+)$",info,re.M)[1].strip()
    url=re.search(r"^!Sample_supplementary_file_1 = (.+\.bw)$",info,re.M)[1].strip().replace("ftp://","https://")
    assert "WGBS" in title
    fields=re.fullmatch(r"(E14\.5|P0\.5) lens (epithelium|fiber), WGBS, rep(\d)",title)
    assert fields,title
    path=RAW/(id+".bw")
    size,digest=download(url,path)
    print(id,size,flush=True)
    return id,*fields.groups(),url,size,digest

def rna(ext):
    part=("metadata/53/SRP144153/sra.sra.SRP144153.MD.gz" if ext=="MD" else 
          f"junctions/53/SRP144153/sra.junctions.SRP144153.ALL.{ext}.gz")
    return ext,BASE+part,*download(BASE+part,RAW/(ext+".gz"))

if __name__=="__main__":
    RAW.mkdir(exist_ok=True)
    ap=argparse.ArgumentParser()
    ap.add_argument("--part",choices=["both","dna","rna"],default="rna")
    args=ap.parse_args()
    with ThreadPoolExecutor(4) as pool:
        if args.part in ("both","rna"):
            rows=list(pool.map(rna,["ID","MD","RR","MM"]))
            measured=pd.DataFrame(rows,columns="kind url bytes sha256".split())
            expected=OUT/"lens_rna_inputs.tsv"
            if expected.is_file():
                pd.testing.assert_frame_equal(measured,pd.read_table(expected))
            else:
                put(measured,expected.name)
        if args.part in ("both","dna"):
            rows=list(pool.map(dna,["GSM"+str(i) for i in range(6596304,6596316)]))
            put(pd.DataFrame(rows,columns="gsm stage tissue rep url bytes sha256".split()),"lens_full_track_hashes.tsv")
