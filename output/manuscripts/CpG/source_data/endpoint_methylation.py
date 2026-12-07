"""Read the same previously frozen CpG sites at later sampled endpoints."""
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor

HERE=Path(__file__).resolve().parent
A=HERE if HERE.name=='source_data' else HERE.parent/'all_switches_dec01'
def later():
    pairs=pd.read_table(A/'cpg_discovery_depth_matched_pairs.tsv')
    features=pd.read_table(A/'daily_frozen_cpg_features.tsv',dtype={'positions':str,'signs':str})
    sites=features[features.fid.isin(set(pairs.fid)|set(pairs.fid_other))][['fid','chrom','positions','signs']].copy()
    for col in ['positions','signs']:sites[col]=sites[col].str.split(',')
    sites=sites.explode(['positions','signs']).rename(columns={'positions':'pos0','signs':'sign'}).astype({'pos0':int,'sign':int})
    size=sites.groupby('fid').size()
    wanted={k:np.sort(v.pos0.unique()) for k,v in sites.groupby('chrom')}
    manifest=pd.read_table(A/'wgbs_manifest.tsv')
    def one(s):
        pf=pq.ParquetFile(A/'wgbs_dyads'/f'{s.file_accession}_{s.md5}.parquet')
        rows=[]
        for i in range(pf.num_row_groups):
            rg=pf.metadata.row_group(i)
            chrom,pos=[rg.column(j).statistics for j in (0,1)]
            if not any(chrom.min<=ch<=chrom.max and np.searchsorted(ps,pos.min)<np.searchsorted(ps,pos.max,side='right') for ch,ps in wanted.items()):continue
            v=pf.read_row_group(i).to_pandas()
            v=v[v.pos0.isin(sites.pos0.unique()) & v.depth.ge(5)]
            rows.append(v)
        x=sites.merge(pd.concat(rows),on=['chrom','pos0'],validate='many_to_one')
        pct=x.depth_times_pct/x.depth
        x['value']=np.where(x.sign>0,pct,100-pct)
        d=x.groupby('fid').value.agg(['mean','count'])
        return d[d['count'].eq(size.reindex(d.index))].reset_index().assign(tissue=s.tissue,stage=s.stage,biosample=s.biosample,flags=s.experiment_flags)
    later=manifest[~manifest.stage.str.startswith('embryonic')]
    with ThreadPoolExecutor(3) as pool:out=pd.concat(pool.map(one,later.itertuples()))
    out.to_csv(HERE/'later_methylation.tsv.gz',sep='\t',index=False)
    print(out.groupby('stage').biosample.nunique(),flush=True)
if __name__=='__main__':later()
