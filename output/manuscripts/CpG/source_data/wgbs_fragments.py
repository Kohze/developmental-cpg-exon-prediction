"""Recover site calls from locus-sized slices of coordinate-sorted public ENCODE WGBS BAMs."""
import gzip
import os
from pathlib import Path
import re
import struct
import subprocess
import tempfile
import time

import requests


BGZF=b"\x1f\x8b\x08\x04\x00\x00\x00\x00"


class RemoteBam:
    def __init__(self,url,size):
        self.url=url
        self.size=size
        self.session=requests.Session()
        _,data=self.blocks(0,min(size,196608))
        if data[:4]!=b"BAM\x01":raise ValueError("Invalid BAM header")
        pos=8+struct.unpack_from("<i",data,4)[0]
        n,=struct.unpack_from("<i",data,pos);pos+=4
        self.refs=[]
        for _ in range(n):
            length,=struct.unpack_from("<i",data,pos);pos+=4
            name=data[pos:pos+length-1].decode();pos+=length
            size_chr,=struct.unpack_from("<i",data,pos);pos+=4
            self.refs.append((name,size_chr))
        if b"SO:coordinate" not in data[:pos]:raise ValueError("BAM is not coordinate sorted")
        self.header=data[:pos]

    def blocks(self,start,end):
        # Each complete BGZF member is independently checksummed by gzip.decompress.
        for attempt in range(4):
            try:
                r=self.session.get(self.url,headers={"Range":f"bytes={start}-{end-1}"},timeout=(10,35))
                r.raise_for_status()
                if r.headers.get("Content-Range")!=f"bytes {start}-{end-1}/{self.size}" or len(r.content)!=end-start:
                    raise ValueError("Wrong BAM range")
                data=r.content
                break
            except (ValueError,requests.RequestException):
                if attempt==3:raise
                time.sleep(2**attempt)
        p=data.find(BGZF)
        if p<0:raise ValueError("No BGZF member")
        first=start+p
        parts=[]
        while p+18<=len(data):
            if data[p:p+4]!=BGZF[:4] or data[p+12:p+16]!=b"BC\x02\x00":raise ValueError("Invalid BGZF chunk")
            n=struct.unpack_from("<H",data,p+16)[0]+1
            if p+n>len(data):break
            parts.append(gzip.decompress(data[p:p+n]));p+=n
        return first,b"".join(parts)

    def record(self,data,p):
        if p+36>len(data):return None
        n,ref,pos,binmqnl,flagcigar,lseq=struct.unpack_from("<iiiIIi",data,p)
        length=binmqnl&255
        if not (36<=n<524288 and p+4+n<=len(data) and 2<=length<=255 and 0<lseq<=10000):return None
        if not (ref==-1 and pos==-1 or 0<=ref<len(self.refs) and 0<=pos<self.refs[ref][1]):return None
        if 32+length+4*(flagcigar&65535)+(lseq+1)//2+lseq>n:return None
        name=data[p+36:p+36+length]
        if name[-1:]!=b"\0" or not all(32<c<127 for c in name[:-1]):return None
        return p+4+n,(ref if ref>=0 else len(self.refs),pos)

    def first_record(self,data):
        for p in range(min(65536,len(data)-36)):
            one=self.record(data,p)
            if one is not None:
                two=self.record(data,one[0])
                if two is not None and two[1]>=one[1]:return p,one[1]
        raise ValueError("No consecutive BAM records")

    def slice(self,chrom,start,end):
        target=next(i for i,(name,_) in enumerate(self.refs) if name==chrom)
        lo=0;hi=self.size
        while hi-lo>600000:
            mid=(lo+hi)//2
            offset,data=self.blocks(mid,min(mid+131072,self.size))
            _,coord=self.first_record(data)
            if coord<(target,start-1000):lo=offset
            else:hi=offset
        pad=262144
        for _ in range(6):
            offset,data=self.blocks(max(0,lo-pad),min(self.size,hi+pad))
            if offset==0:p=len(self.header);first=self.record(data,p)[1]
            else:p,first=self.first_record(data)
            payload=[];last=first
            while (rec:=self.record(data,p)) is not None:
                after,coord=rec
                if coord<last:raise ValueError("Unsorted BAM slice")
                last=coord
                if coord>(target,end+1000):break
                if coord>=(target,start-1000):payload.append(data[p:after])
                p=after
            if first<(target,start-1000) and last>(target,end+1000):
                return self.header+b"".join(payload)
            pad*=2
        raise ValueError("BAM slice does not bracket the requested region")


def fragment_calls(binary,chrom,sites,*,by_strand=False):
    # A named input avoids WSL interop retaining the write end of a Windows stdin pipe.
    with tempfile.TemporaryDirectory() as scratch:
        path=Path(scratch)/"slice.bam";path.write_bytes(binary)
        if os.name=="nt":
            linux="/mnt/"+path.drive[0].lower()+path.as_posix()[2:]
            command=["wsl","-d","Ubuntu","--","samtools","view",linux]
        else:command=["samtools","view",str(path)]
        proc=subprocess.run(command,capture_output=True,check=True,timeout=45)
    calls={};fragment_strands={}
    for line in proc.stdout.decode().splitlines():
        a=line.split("\t");flag=int(a[1])
        if flag&0xf04 or int(a[4])<30 or a[2]!=chrom or (flag&1 and not flag&2):continue
        tags={v[:2]:v[5:] for v in a[11:]}
        strand=tags.get("XB")
        if strand not in ("C","G"):continue
        rg=tags.get("RG","");rpos=int(a[3])-1;qpos=0
        fragment=calls.setdefault((rg,a[0]),{})
        if by_strand:
            fragment_strands.setdefault((rg,a[0]),set()).add(strand)
        for n,op in re.findall(r"(\d+)([MIDNSHP=X])",a[5]):
            n=int(n)
            if op in "M=X":
                for site in sites:
                    pos=site+(strand=="G")
                    idx=qpos+pos-rpos
                    if not (rpos<=pos<rpos+n and 5<=idx<len(a[9])-5 and ord(a[10][idx])-33>=20):continue
                    base=a[9][idx];valid="CT" if strand=="C" else "GA"
                    if base not in valid:continue
                    state=int(base==valid[0])
                    if site not in fragment:fragment[site]=state
                    elif fragment[site]!=state:fragment[site]=None
            if op in "MIS=X":qpos+=n
            if op in "MDN=X":rpos+=n
    if by_strand:
        return [(next(iter(fragment_strands[name])),{k:v for k,v in f.items() if v is not None})
                for name,f in calls.items() if f and len(fragment_strands[name])==1]
    return [{k:v for k,v in f.items() if v is not None} for f in calls.values() if f]
