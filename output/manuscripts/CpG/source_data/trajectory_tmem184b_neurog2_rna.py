"""Count exact Tmem184b junctions and verify SRA spot totals in GSE155677 bulk RNA."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import pandas as pd
import requests

root=Path(__file__).resolve().parent
def probes():
    path=root/"trajectory_tmem184b_neurog2_probes.tsv"
    if not path.exists():
        r=requests.get("https://api.genome.ucsc.edu/getData/sequence",params=dict(genome="mm10",chrom="chr15",start=79362865,end=79365304),timeout=30)
        r.raise_for_status()
        seq=r.json()["dna"].upper()
        rows=[]
        for name,a,b in [("left",79362885,79363657),("right",79363678,79365284),("skip",79362885,79365284)]:
            s=seq[a-79362865-16:a-79362865]+seq[b-79362865:b-79362865+16]
            rows.append(dict(junction=name,left_end=a,right_start=b,sequence=s))
        pd.DataFrame(rows).to_csv(path,sep="\t",index=False)
    return pd.read_table(path)
def count(row,cache,vdb,table):
    path=cache/(row.Run+".sra")
    if not path.exists():
        tmp=path.with_suffix(".partial")
        with requests.get(f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{row.Run}/{row.Run}",stream=True,timeout=120) as resp,tmp.open("wb") as w:
            resp.raise_for_status()
            for chunk in resp.iter_content(2**20):w.write(chunk)
            w.flush()
            assert w.tell()==int(resp.headers["Content-Length"])
        tmp.replace(path)
    words={}
    for r in table.itertuples():
        for k in (10,12,16):
            s=r.sequence[16-k:16+k].encode()
            words[r.junction,k]=(s,s.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1])
    shortest=[w for (_,k),pair in words.items() if k==10 for w in pair]
    totals=dict.fromkeys(words,0);n=0
    with subprocess.Popen([vdb,str(path),"-T","SEQUENCE","-f","tab","-C","READ,READ_LEN"],stdout=subprocess.PIPE) as proc:
        while chunk:=proc.stdout.read(2**20):
            if not chunk.endswith(b"\n"):chunk+=proc.stdout.readline()
            n+=chunk.count(b"\n")
            if not any(w in chunk for w in shortest):continue
            for line in chunk.splitlines():
                if not any(w in line for w in shortest):continue
                seq,lens=line.split(b"\t");reads=[];offset=0
                for length in map(int,lens.split(b",")):
                    reads.append(seq[offset:offset+length]);offset+=length
                assert offset==len(seq)
                for key,pair in words.items():
                    totals[key]+=any(w in read for read in reads for w in pair)
        assert proc.wait()==0
    assert n==row.spots
    print(row.Run,n,totals,flush=True)
    return [dict(run=row.Run,gsm=row.SampleName,spots=n,junction=j,anchor=k,fragments=v) for (j,k),v in totals.items()]
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,required=True);p.add_argument("--vdb",required=True)
    args=p.parse_args();args.cache.mkdir(parents=True,exist_ok=True)
    t=probes();d=pd.read_csv(root/"trajectory_tmem184b_neurog2_runinfo.csv")
    assert len(d)==8 and d.Experiment.nunique()==4
    with ThreadPoolExecutor(4) as pool:
        out=[r for result in pool.map(lambda x:count(x,args.cache,args.vdb,t),d.itertuples()) for r in result]
    pd.DataFrame(out).to_csv(root/"trajectory_tmem184b_neurog2_junctions.tsv",sep="\t",index=False)


