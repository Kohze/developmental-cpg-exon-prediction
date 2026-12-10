"""Count exact Herc4 junction words in archived hepatic-marker-positive GSE87795 cells."""
import gzip
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd

OUT=Path(__file__).resolve().parents[1]/'source_data'
ROOT=OUT.parents[3].parent
REF=ROOT/'analysis/tissue_switches/heart_reference'
CACHE=ROOT/'analysis_cache/splice_followup_20261207'

def probes():
    _,offset,width,stride=pd.read_table(REF/'genome.fa.fai',header=None,index_col=0).loc['chr10']
    def pos(k):return offset+k//width*stride+k%width
    with (REF/'genome.fa').open('rb') as f:
        def part(a,b):
            f.seek(pos(a))
            return b''.join(f.read(pos(b-1)-pos(a)+1).upper().split())
        words={}
        for label,(left,right) in {'left':(63299239,63303844),'right':(63303868,63306347),'skip':(63299239,63306347)}.items():
            w=part(left-12,left)+part(right,right+12)
            for probe in (w,w.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]):words[probe]=label
    hits=set();gene=None;seq=[]
    def finish():
        s=b''.join(seq)
        if any(w in s for w in words):hits.add(gene)
    with gzip.open(REF/'gencode.vM21.transcripts.fa.gz','rb') as f:
        for line in f:
            if line.startswith(b'>'):
                finish();seq=[]
                gene=line.split(b'|')[1].split(b'.')[0]
            else:seq.append(line.strip().upper())
        finish()
    assert hits=={b'ENSMUSG00000020064'}
    return words

def main():
    cells=pd.read_table(OUT/'herc4_cell_manifest.tsv')
    words=probes()
    with tempfile.TemporaryDirectory() as work:
        pattern=Path(work)/'junctions.txt'
        pattern.write_bytes(b'\n'.join(words)+b'\n')
        def search(r):
            source=CACHE/'reviewer'/r.run/(r.run+'.sra')
            cmd=[str(CACHE/'toolkit/vdb-dump.exe'),str(source),'-T','SEQUENCE','-N','-I','-f','tab','-C','READ_LEN,READ,(INSDC:quality:text:phred_33)QUALITY']
            with subprocess.Popen(cmd,stdout=subprocess.PIPE) as p:
                filtered=subprocess.run(['rg','--text','-F','-f',str(pattern),'-'],stdin=p.stdout,stdout=subprocess.PIPE)
                assert filtered.returncode in (0,1) and p.wait()==0
            counts=dict(left=0,right=0,skip=0,conflict=0)
            for line in filtered.stdout.splitlines():
                _,lens,seq,qual=line.split(b'\t')
                lengths=list(map(int,re.findall(rb'\d+',lens)))
                assert sum(lengths)==len(seq)==len(qual)
                start=0;routes=set()
                for length in lengths:
                    for w,label in words.items():
                        i=seq.find(w,start,start+length)
                        while i!=-1:
                            if min(qual[i:i+len(w)])>=53:routes.add(label)
                            i=seq.find(w,i+1,start+length)
                    start+=length
                if 'skip' in routes and len(routes)>1:counts['conflict']+=1
                else:
                    for label in routes:counts[label]+=1
            return [r.run,r.stage,r.replicate,r.read_count,*counts.values()]
        with ThreadPoolExecutor(4) as pool:rows=list(pool.map(search,cells.itertuples()))
    pd.DataFrame(rows,columns='run stage replicate spots left right skip conflict'.split()).to_csv(OUT/'herc4_cell_reads.tsv',sep='\t',index=False)
if __name__=='__main__':main()
