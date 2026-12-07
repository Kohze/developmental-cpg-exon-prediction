"""Match the initial methylation and trough genome-wide before measuring recovery."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A
ST=['E11.5','E14.5','E15.5']
def run():
    target=pd.read_table(HERE/'trajectory_return_site_depth.tsv')
    target=target[(target.gene=='Tcf12')&(target.source=='Local CpG')&target.stage.isin(ST)].copy()
    target['order']=target.stage.map(ST.index)
    target=target.sort_values(['order','specimen'])
    baseline=target.groupby('stage').pct.mean()
    manifest=pd.read_table(A/'wgbs_manifest.tsv').set_index('file_accession')
    sources=[A/'wgbs_dyads'/f'{r.accession}_{manifest.loc[r.accession,"md5"]}.parquet' for r in target.itertuples()]
    def collect(ch):
        frames=[]
        for i,path in enumerate(sources):
            d=pq.read_table(path,filters=[('chrom','=',ch),('depth','>=',5)],columns=['pos0','depth','depth_times_pct']).to_pandas().set_index('pos0')
            frames.append(pd.DataFrame({f'n{i}':d.depth,f'p{i}':d.depth_times_pct/d.depth},index=d.index))
        q=pd.concat(frames,axis=1,join='inner')
        initial=(q.p0+q.p1)/2;low=(q.p2+q.p3)/2
        close=(abs(initial-baseline['E11.5'])<=5)&(abs(low-baseline['E14.5'])<=5)
        v=q[close].copy();v['initial']=initial[close];v['low']=low[close]
        v['return']=(v.p4+v.p5)/2-v.low
        v['depth_match']=((v[[f'n{i}' for i in range(6)]].to_numpy()/target.depth.to_numpy()>=.5)&(v[[f'n{i}' for i in range(6)]].to_numpy()/target.depth.to_numpy()<=2)).all(axis=1)
        v['chrom']=ch
        return v.reset_index(),dict(chrom=ch,callable=len(q),matched=len(v))
    with ThreadPoolExecutor(2) as pool:out=list(pool.map(collect,[f'chr{i}' for i in range(1,20)]))
    z=pd.concat([d for d,_ in out]);z.to_csv(HERE/'trajectory_return_autosome_matches.tsv.gz',sep='\t',index=False)
    pd.DataFrame([s for _,s in out]).to_csv(HERE/'trajectory_return_autosome_manifest.tsv',sep='\t',index=False)
    index=(z.chrom=='chr9')&(z.pos0==72156447);assert index.sum()==1
    ref=z[index].iloc[0];rows=[]
    for group,mask in [('all',~index),('depth_matched',~index & z.depth_match),('chromosome_9',~index & (z.chrom=='chr9')),('other_chromosomes',z.chrom!='chr9')]:
        v=z[mask];values=v['return']
        rows.append(dict(group=group,controls=len(v),median=values.median(),q25=values.quantile(.25),q75=values.quantile(.75),target=ref['return'],at_least_target=(values>=ref['return']).sum(),positive=(values>0).mean()))
    scores=pd.DataFrame(rows);scores.to_csv(HERE/'trajectory_return_autosome_summary.tsv',sep='\t',index=False)
    print(scores.to_string(index=False),flush=True)
if __name__=='__main__':run()
