"""Read a fixed 25-kb flank on each side of the Tmem184b cassette from the indexed dyad tables used for discovery."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A,age
UP=79363678
DOWN=79363657
def run():
    manifest=pd.read_table(A/'wgbs_manifest.tsv')
    stages=[f'embryonic {a}.5 days' for a in range(10,17)]
    m=manifest[manifest.tissue.isin(['forebrain','hindbrain','midbrain']) & manifest.stage.isin(stages)]
    assert m.groupby(['tissue','stage']).size().eq(2).all() and len(m)==42
    def load(s):
        pf=pq.ParquetFile(A/'wgbs_dyads'/f'{s.file_accession}_{s.md5}.parquet')
        rows=[]
        for i in range(pf.num_row_groups):
            rg=pf.metadata.row_group(i)
            chrom,pos=(rg.column(j).statistics for j in (0,1))
            if not (chrom.min<='chr15'<=chrom.max and pos.min<=UP+25000 and pos.max>=DOWN-25000):continue
            v=pf.read_row_group(i).to_pandas()
            v=v[(v.chrom=='chr15')&v.pos0.between(DOWN-25000,UP+25000)&(v.depth>=5)].copy()
            v['meth']=v.depth_times_pct/v.depth
            rows.append(v[['pos0','depth','meth']])
        return pd.concat(rows).assign(tissue=s.tissue,stage=age(s.stage),biosample=s.biosample,accession=s.file_accession,md5=s.md5)
    with ThreadPoolExecutor(4) as pool:d=pd.concat(pool.map(load,m.itertuples()))
    assert not d.duplicated(['biosample','pos0']).any()
    d.to_csv(HERE/'trajectory_tmem184b_region_calls.tsv.gz',sep='\t',index=False)
    print(len(d),d.pos0.nunique(),d.biosample.nunique())
if __name__=='__main__':run()
