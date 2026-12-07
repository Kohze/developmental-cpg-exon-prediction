"""Enumerate callable CpG pairs in the same 50-kb upstream flank of Elmo2."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A,STAGES,age
def main():
    m=pd.read_table(A/'wgbs_manifest.tsv');m['stage']=m.stage.map(age)
    stages=STAGES[1:7]
    m=m[(m.tissue.isin(['forebrain','midbrain'])&m.stage.isin(stages))|((m.tissue=='hindbrain')&m.stage.isin(['E12.5','E13.5']))]
    start=165326479
    def read(r):
        x=pq.read_table(A/'wgbs_dyads'/f'{r.file_accession}_{r.md5}.parquet',filters=[('chrom','=','chr2'),('pos0','>=',start),('pos0','<',start+49999),('depth','>=',5)]).to_pandas()
        return (x.set_index('pos0').depth_times_pct/x.set_index('pos0').depth).rename((r.tissue,r.stage,r.biosample))
    with ThreadPoolExecutor(4) as pool:d=pd.concat(pool.map(read,m.itertuples()),axis=1).dropna().sort_index()
    coords=d.index.to_numpy()
    a,b=np.where(np.triu(np.ones((len(d),len(d)),dtype=bool),1))
    dist=coords[b]-coords[a];k=(dist>=10)&(dist<=300);a,b=a[k],b[k]
    pairs=pd.DataFrame({'a0':coords[a],'b0':coords[b]})
    dh=d['hindbrain'];loss=dh['E12.5'].mean(axis=1)-dh['E13.5'].mean(axis=1);gap=dh['E12.5'].min(axis=1)-dh['E13.5'].max(axis=1)
    qualified=((loss>=15)&(gap>=5)).to_numpy()
    pairs['discovery_both']=qualified[a]&qualified[b]
    named=[165327488,165327674,165327694];pairs['shares_focal_site']=pairs.a0.isin(named)|pairs.b0.isin(named)
    for t,i0 in [('forebrain',0),('midbrain',1)]:
        raw=np.stack([d[t][s].to_numpy() for s in stages],axis=1)
        p=(raw[a]+raw[b])/2
        def matches(x):
            delta=np.diff(x,axis=1);peak=np.abs(delta).max(1);return (delta[:,i0]<0)&np.isclose(-delta[:,i0],peak)&(np.isclose(abs(delta),peak[:,None]).sum(1)==1)
        pairs[t+'_mean']=matches(p.mean(2))
        pairs[t+'_hits']=sum(matches(p[:,np.arange(6),c]).astype(int) for c in product(range(2),repeat=6))
    pairs.to_csv(HERE/'trajectory_elmo2_flank_pairs.tsv.gz',sep='\t',index=False)
    print('dyads',len(d),'callable pairs',len(pairs))
    for k,g in pairs.groupby(['discovery_both','shares_focal_site']):
        print(k,len(g),(g.forebrain_mean&g.midbrain_mean).sum(),((g.forebrain_hits==64)&(g.midbrain_hits==64)).sum())
    print(pairs.query('forebrain_hits==64 and midbrain_hits==64').to_string(index=False))
if __name__=='__main__':main()
