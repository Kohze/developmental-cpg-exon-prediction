"""Freeze whole pre-return trajectories, then compare E15.5 and later measurements."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A
PRE=['E10.5','E11.5','E12.5','E13.5','E14.5']
def run():
    base=pd.read_table(HERE/'trajectory_return_autosome_matches.tsv.gz')
    samples=pd.read_table(HERE/'trajectory_return_site_depth.tsv')
    samples=samples[(samples.gene=='Tcf12')&(samples.source=='Local CpG')]
    info=pd.read_table(A/'wgbs_manifest.tsv').set_index('file_accession')
    def one(spec):
        path=A/'wgbs_dyads'/f'{spec.accession}_{info.loc[spec.accession,"md5"]}.parquet'
        rows=[]
        for ch,g in base.groupby('chrom'):
            raw=pq.read_table(path,filters=[('chrom','=',ch),('depth','>=',5)],columns=['pos0','depth','depth_times_pct']).to_pandas()
            v=raw[raw.pos0.isin(g.pos0)].copy()
            rows.append(pd.DataFrame({'chrom':ch,'pos0':v.pos0,spec.specimen:v.depth_times_pct/v.depth}))
        return pd.concat(rows)
    extra=samples[~samples.stage.isin(['E11.5','E14.5','E15.5'])]
    with ThreadPoolExecutor(3) as pool:
        for q in pool.map(one,extra.itertuples()):base=base.merge(q,on=['chrom','pos0'],how='left',validate='one_to_one')
    for stage,g in extra.groupby('stage'):
        base[stage]=base[g.specimen].mean(axis=1,skipna=False)
    base['E11.5']=base.initial;base['E14.5']=base.low
    target=(base.chrom=='chr9')&(base.pos0==72156447);r=base[target].iloc[0]
    dist=(base[PRE]-r[PRE].astype(float)).abs().max(axis=1,skipna=False)
    results=[]
    for tol in (5,7.5,10,15):
        for depth in (False,True):
            subset=base[(dist<=tol)&(~target)&(base.depth_match if depth else True)]
            vals=subset['return']
            results.append(dict(tolerance=tol,depth_filter=depth,n=len(vals),median=vals.median(),at_least_target=(vals>=r['return']).sum(),pct_ge=(vals>=r['return']).mean()*100))
    summary=pd.DataFrame(results);summary.to_csv(HERE/'trajectory_return_preprofile_summary.tsv',sep='\t',index=False)
    stagecols=PRE+['return','E16.5','P0']
    base['pre_max_error']=dist;base[['chrom','pos0','depth_match','pre_max_error',*stagecols]].to_csv(HERE/'trajectory_return_preprofile_controls.tsv.gz',sep='\t',index=False)
    print(summary.round(2).to_string(index=False))
if __name__=='__main__':run()
