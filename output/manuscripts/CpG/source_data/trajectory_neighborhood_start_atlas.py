"""Archive public mm10 CAGE and RefSeq transcript records across the measured neighborhood."""
from pathlib import Path
import gzip,json
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import requests
root=Path(__file__).resolve().parent
def get(track):
    path=root/f'trajectory_neighborhood_{track}.json.gz'
    if not path.exists():
        r=requests.get('https://api.genome.ucsc.edu/getData/track',params={'genome':'mm10','track':track,'chrom':'chr8','start':83555000,'end':83655000},timeout=90)
        r.raise_for_status()
        d=r.json();assert track in d and not d.get('maxItemsLimit')
        with gzip.open(path,'wt',encoding='utf8') as f:json.dump(d,f)
    with gzip.open(path,'rt',encoding='utf8') as f:return json.load(f)[track]
def run():
    with ThreadPoolExecutor(2) as pool:cage,ref=list(pool.map(get,['robustPeaks','ncbiRefSeq']))
    anchor=83622279
    peaks=pd.DataFrame(cage)[['name','chromStart','chromEnd','thickStart','strand']].assign(distance=lambda v:(v.thickStart-anchor).abs()).sort_values('distance')
    peaks.to_csv(root/'trajectory_neighborhood_cage_peaks.tsv',sep='\t',index=False)
    tx=pd.DataFrame(ref)
    tx=tx[['name','name2','txStart','txEnd','strand']].assign(tss=lambda a:a.txStart.where(a.strand=='+',a.txEnd-1))
    tx['distance']=(tx.tss-anchor).abs();tx=tx.sort_values('distance')
    tx.to_csv(root/'trajectory_neighborhood_refseq_starts.tsv',sep='\t',index=False)
    print(peaks.head(8).to_string(index=False));print(tx.head(8).to_string(index=False))
if __name__=='__main__':run()
