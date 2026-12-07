"""Conditional read-sampling uncertainty in the two frozen developmental returns."""
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A,age
def collect():
    x=pd.read_table(HERE/'trajectory_return_specimen_series.tsv')
    features=pd.read_table(A/'cpg_discovery_depth_matched_pairs.tsv').set_index('gene')
    manifest=pd.read_table(A/'wgbs_manifest.tsv').set_index('biosample')
    rows=[]
    for r in x[x.source.isin(['Local CpG','Distant CpG'])].itertuples():
        f=features.loc[r.gene]
        if isinstance(f,pd.DataFrame):f=f[f.fid==r.fid].iloc[0]
        suffix='' if r.source=='Local CpG' else '_other'
        chrom=f['chrom'+suffix];pos=int(f['positions'+suffix]);m=manifest.loc[r.specimen]
        tab=pq.read_table(A/'wgbs_dyads'/f'{m.file_accession}_{m.md5}.parquet',filters=[('chrom','=',chrom),('pos0','=',pos)]).to_pandas()
        assert len(tab)==1
        n=int(tab.depth.iat[0]);pct=tab.depth_times_pct.iat[0]/n
        assert abs(r.value-pct)<.001
        # A weighted mean of integer strand percentages is within one percentage
        # point of the underlying combined fraction under rounding or truncation.
        counts=[k for k in range(n+1) if abs(100*k/n-pct)<1+1e-8]
        assert counts
        rows.append(dict(gene=r.gene,tissue=r.tissue,source=r.source,stage=r.stage,specimen=r.specimen,accession=m.file_accession,chrom=chrom,pos0=pos,depth=n,pct=pct,kmin=min(counts),kmax=max(counts)))
    z=pd.DataFrame(rows);z.to_csv(HERE/'trajectory_return_site_depth.tsv',sep='\t',index=False)
    return z
def score(z):
    rows=[];rng=np.random.default_rng(20261202)
    for (gene,source),g in z.groupby(['gene','source']):
        turn='E14.5' if gene=='Tcf12' else 'E12.5'
        # Direction chosen for the nominated protected-call change; the distant
        # controls have their own signed calibration (both negative in this panel).
        sign=-1 if gene=='Tcf12' or source=='Distant CpG' else 1
        for weight in [1,.5]:
            draws=[]
            for stage in ['E11.5',turn,'E15.5']:
                q=g[g.stage==stage];assert len(q)==2
                # Choose the least favorable compatible count for each leg.
                col='kmin' if ((stage==turn)==(sign==1)) else 'kmax'
                k=q[col].to_numpy();n=q.depth.to_numpy()
                p=rng.beta(.5+k*weight,.5+(n-k)*weight,size=(100000,2))
                draws.append(p.mean(axis=1)*100)
            entry=sign*(draws[1]-draws[0]);recovery=sign*(draws[1]-draws[2])
            for leg,v in [('entry',entry),('return',recovery)]:
                lo,med,hi=np.quantile(v,[.025,.5,.975])
                rows.append(dict(gene=gene,source=source,depth_weight=weight,leg=leg,lower=lo,median=med,upper=hi,both_positive=((entry>0)&(recovery>0)).mean()))
    scores=pd.DataFrame(rows);scores.to_csv(HERE/'trajectory_return_site_uncertainty.tsv',sep='\t',index=False)
    print(scores[scores.source=='Local CpG'].round(3).to_string(index=False))
if __name__=='__main__':score(collect())
