"""Recount competing Herc4 junctions in GSE90047 and retain every archived run."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import gzip
from pathlib import Path
import pandas as pd
import requests
from scipy.io import mmread

DATA=Path(__file__).resolve().parents[1]/'source_data'
BASE='https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra'

def extract(study,label):
    pair=study[-2:]
    urls={k:f'{BASE}/junctions/{pair}/{study}/sra.junctions.{study}.ALL.{k}.gz' for k in ['MM','RR','ID']}
    urls['MD']=f'{BASE}/metadata/{pair}/{study}/sra.sra.{study}.MD.gz'
    def fetch(item):
        k,url=item
        r=requests.get(url,timeout=(20,180))
        r.raise_for_status()
        return k,r.content
    with ThreadPoolExecutor(4) as pool:
        blocks=dict(pool.map(fetch,urls.items()))
    def table(key):return pd.read_table(BytesIO(blocks[key]),compression='gzip')
    loc=table('RR')
    runs=table('ID').merge(table('MD')[['rail_id','external_id','sample_acc','sample_title']],on='rail_id',validate='one_to_one')
    with gzip.GzipFile(fileobj=BytesIO(blocks['MM'])) as stream:
        matrix=mmread(stream).tocsr()
    assert matrix.shape==(len(loc),len(runs))
    site=loc.chromosome.eq('chr10')&loc.strand.eq('+')
    l=site&loc.start.eq(63299240);r=site&loc.end.eq(63306347)
    for column,mask in [('left_inc',l&loc.end.eq(63303844)),('right_inc',r&loc.start.eq(63303869)),('bypass',l&r),
                       ('left_total',l),('right_total',r)]:
        runs[column]=matrix[mask.to_numpy()].sum(axis=0).A1
    for side in ['left','right']:
        runs[side+'_pct']=100*runs[side+'_inc']/runs[side+'_total'].where(runs[side+'_total']>0)
    runs['both20']=runs[['left_total','right_total']].min(axis=1)>=20
    runs['mean_pct']=(runs.left_pct+runs.right_pct)/2
    assert runs.external_id.is_unique
    runs.to_csv(DATA/f'herc4_{label}_runs.tsv',sep='\t',index=False)
    pd.DataFrame([[url,len(blocks[k]),sha256(blocks[k]).hexdigest()] for k,url in urls.items()],
                 columns=['url','bytes','sha256']).to_csv(DATA/f'herc4_{label}_inputs.tsv',sep='\t',index=False)
if __name__=='__main__':
    extract('SRP093634','sorted')
    extract('SRP159428','erythroid')
