"""Recount Dlk1 C/C2 for the distributed SRP110806 run manifest using recount3."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import io
import pandas as pd
import requests
from scipy.io import mmread

root=Path(__file__).resolve().parent
def get(path):
    base='https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra'
    response=requests.get(base+'/'+path,timeout=120)
    response.raise_for_status()
    return io.BytesIO(response.content)
if __name__=='__main__':
    paths=[f'junctions/06/SRP110806/sra.junctions.SRP110806.ALL.{ext}.gz' for ext in ['ID','RR','MM']]
    with ThreadPoolExecutor(3) as pool:
        ids,edges,counts=pool.map(get,paths)
    runs=pd.read_table(ids,compression='gzip')
    loc=pd.read_table(edges,compression='gzip')
    with gzip.GzipFile(fileobj=counts) as f: matrix=mmread(f).tocsr()
    assert matrix.shape==(len(loc),len(runs))
    for route,end in [('C',109460111),('C2',109460117)]:
        row,=loc.index[(loc.chromosome=='chr12')&(loc.strand=='+')&(loc.start==109459893)&(loc.end==end)]
        runs[route]=matrix[row].toarray().ravel()
    meta=pd.read_table(root/'fetal_temporal_external_counts.tsv').drop(columns=['C','C2'])
    out=meta.merge(runs[['rail_id','C','C2']],on='rail_id',validate='one_to_one')
    assert len(out)==len(meta) and out.sample_acc.is_unique
    out.to_csv(root/'fetal_temporal_external_counts.tsv',sep='\t',index=False)
