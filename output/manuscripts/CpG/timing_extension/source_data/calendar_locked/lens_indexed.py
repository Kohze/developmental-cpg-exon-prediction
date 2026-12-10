"""Batch exact HTTP range reads for frozen CpGs in the authors' original BigWigs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse,hashlib,re,struct,threading,time,zlib,tempfile
import numpy as np
import pandas as pd
import requests
from nominate import OUT,put
from lens_fetch import metadata

local=threading.local()
def ranged(url,lo,hi):
    if not hasattr(local,"session"):local.session=requests.Session()
    cache=Path(tempfile.gettempdir())/"cpg-lens-byte-cache"/url.split("/")[-1][:10]
    cache.mkdir(parents=True,exist_ok=True)
    target=cache/(str(lo)+"-"+str(hi))
    if target.is_file() and target.stat().st_size==hi-lo:return target.read_bytes()
    for attempt in range(7):
        try:
            r=local.session.get(url,headers={"Range":f"bytes={lo}-{hi-1}","Accept-Encoding":"identity"},timeout=45)
            r.raise_for_status()
            assert r.status_code==206 and len(r.content)==hi-lo,(r.status_code,len(r.content),lo,hi)
            target.write_bytes(r.content)
            return r.content
        except (requests.RequestException,AssertionError):
            if attempt==6:raise
            time.sleep(min(35,2**attempt))

def extract(id,sites):
    dest=OUT/"lens_raw"/(id+"_indexed.tsv")
    if dest.exists():return pd.read_table(dest)
    m=metadata(id).replace("\r","")
    title=re.search(r"^!Sample_title = (.+)$",m,re.M)[1].strip()
    stage,tissue,rep=re.fullmatch(r"(E14\.5|P0\.5) lens (epithelium|fiber), WGBS, rep(\d)",title).groups()
    url=re.search(r"^!Sample_supplementary_file_1 = (.+\.bw)$",m,re.M)[1].replace("ftp://","https://")
    head=requests.head(url,timeout=30)
    head.raise_for_status()
    header=ranged(url,0,4096)
    magic,version,nzoom,tree,data,index,_,_,_,summary,buffer,_=struct.unpack_from("<IHHQQQHHQQIQ",header)
    assert magic==0x888ffc26 and version==4 and buffer>0
    _,mini,maxi,_,_=struct.unpack_from("<Qdddd",header,summary)
    assert 0<=mini<maxi<=100 and maxi>1
    first_zoom=struct.unpack_from("<IIQQ",header,64)[2]
    chromtree=header[tree:data] if data<=len(header) else ranged(url,tree,data)
    magic,_,ks,vs,_,_=struct.unpack_from("<IIIIQQ",chromtree)
    assert magic==0x78CA8C91 and vs==8
    chromids={}
    def chrnode(at):
        leaf,_,num=struct.unpack_from("<BBH",chromtree,at)
        p=at+4
        for z in range(num):
            key=chromtree[p:p+ks].split(b"\0")[0].decode("ascii");p+=ks
            if leaf:chromids[key]=struct.unpack_from("<II",chromtree,p)[0]
            else:chrnode(struct.unpack_from("<Q",chromtree,p)[0]-tree)
            p+=8
    chrnode(32)
    required={}
    for r in sites.itertuples():required.setdefault(chromids[r.chrom],set()).update([int(r.pos0),int(r.pos0)+1])
    required={c:np.array(sorted(q)) for c,q in required.items()}
    # One indexed-range fetch contains the entire full-resolution R tree, before the first zoom track.
    rtree=ranged(url,index,first_zoom)
    assert struct.unpack_from("<I",rtree)[0]==0x2468ace0
    blocks={}
    def traverse(at):
        leaf,_,num=struct.unpack_from("<BBH",rtree,at)
        pos=at+4
        for z in range(num):
            c0,p0,c1,p1,where=struct.unpack_from("<IIIIQ",rtree,pos)
            matches=[]
            for chrom,q in required.items():
                if c0<=chrom<=c1:
                    lo=np.searchsorted(q,p0) if chrom==c0 else 0
                    hi=np.searchsorted(q,p1) if chrom==c1 else len(q)
                    if lo<hi:matches.append((chrom,q[lo:hi]))
            if leaf:
                cnt=struct.unpack_from("<Q",rtree,pos+24)[0]
                if matches:blocks[(where,cnt)]=matches
                pos+=32
            else:
                if matches:traverse(where-index)
                pos+=24
    traverse(48)
    def block(entry):
        (loc,length),queries=entry
        raw=ranged(url,loc,loc+length)
        buf=zlib.decompress(raw)
        at=0;values={}
        query=dict(queries)
        while at<len(buf):
            chrom,begin,end,step,span,kind,_,count=struct.unpack_from("<IIIIIBBH",buf,at)
            at+=24
            fmt={1:"<IIf",2:"<If",3:"<f"}[kind]
            size=struct.calcsize(fmt)*count
            if chrom in query:
                points=set(query[chrom])
                for j,rec in enumerate(struct.iter_unpack(fmt,buf[at:at+size])):
                    if kind==1:start,stop,v=rec
                    elif kind==2:start,v=rec;stop=start+span
                    else:start=begin+step*j;stop=start+span;v=rec[0]
                    if stop==start+1:
                        if start in points:values[chrom,start]=v
                    else:
                        for k in points:
                            if start<=k<stop:values[chrom,k]=v
            at+=size
        assert at==len(buf)
        return loc,length,hashlib.sha256(raw).hexdigest(),values
    found={};hashes=[]
    with ThreadPoolExecutor(3) as pool:
        for loc,length,digest,d in pool.map(block,blocks.items()):
            assert not (set(found)&set(d))
            found.update(d);hashes.append((id,loc,length,digest))
    rows=[]
    for x in sites.itertuples():
        q=(chromids[x.chrom],int(x.pos0))
        c=found.get(q,np.nan);g=found.get((q[0],q[1]+1),np.nan)
        vs=[v for v in [c,g] if np.isfinite(v)]
        rows.append((id,stage,tissue,rep,x.gene_id,x.chrom,int(x.pos0),c,g,np.mean(vs) if vs else np.nan,
                     url,head.headers["Content-Length"],head.headers.get("ETag"),head.headers.get("Last-Modified"),mini,maxi))
    rows=pd.DataFrame(rows,columns="gsm stage tissue rep gene_id chrom pos0 ref_c complementary_g dyad url bytes etag modified track_min track_max".split())
    rows.to_csv(dest,sep="\t",index=False)
    pd.DataFrame(hashes,columns=["gsm","offset","bytes","sha256"]).to_csv(OUT/"lens_raw"/(id+"_ranges.tsv"),sep="\t",index=False)
    print("Independently decoded",id,len(blocks),"blocks for",len(rows),"sites",flush=True)
    return rows

if __name__=="__main__":
    (OUT/"lens_raw").mkdir(exist_ok=True)
    args=argparse.ArgumentParser()
    args.add_argument("--start",type=int,default=6596304)
    args.add_argument("--stop",type=int,default=6596315)
    args=args.parse_args()
    sites=pd.read_table(OUT/"early_disjoint_pairs.tsv")
    for i in range(args.start,args.stop+1):extract("GSM"+str(i),sites)
