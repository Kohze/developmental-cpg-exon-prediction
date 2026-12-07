"""Resolve each dyad of the exploratory Prrc2b candidate on the triplet's common RNA support."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A,STAGES,age
def main():
    pair=pd.read_table(A/'cpg_discovery_depth_matched_pairs.tsv').query("gene=='Prrc2b' and fid==1270").iloc[0]
    sites=list(map(int,pair.positions.split(',')))
    signs=np.array(list(map(int,pair.signs.split(','))))
    manifest=pd.read_table(A/'wgbs_manifest.tsv')
    manifest=manifest[manifest.tissue.isin(['forebrain','midbrain','hindbrain','liver'])&manifest.stage.map(age).isin(STAGES)]
    def one(row):
        src=A/'wgbs_dyads'/f'{row.file_accession}_{row.md5}.parquet'
        x=pq.read_table(src,filters=[('chrom','=',pair.chrom),('pos0','in',sites),('depth','>=',5)]).to_pandas()
        assert x.pos0.is_unique
        x['pct']=x.depth_times_pct/x.depth
        return x.assign(biosample=row.biosample,tissue=row.tissue,stage=age(row.stage),file=row.file_accession)
    file=HERE/'trajectory_prrc2b_dyads.tsv'
    if not file.exists():
        with ThreadPoolExecutor(4) as pool:d=pd.concat(pool.map(one,manifest.itertuples()))
        d.to_csv(file,sep='\t',index=False)
    d=pd.read_table(file)
    mat=d.pivot(index=['biosample','tissue','stage'],columns='pos0',values='pct')[sites].dropna()
    group=mat.groupby(['tissue','stage'])
    pct=group.mean()[group.size()==2]
    oriented=pct*signs
    disc=pd.read_table(A/'daily_one_discovery_per_event.tsv')
    ev=disc[disc.event==pair.event].iloc[0];dy=(ev.left_delta+ev.right_delta)/2
    ex=pd.read_table(HERE/'external_trajectory_predictions.tsv.gz').query('fid==1270').copy()
    rows=[]
    for keep in [v for k in [1,2,3] for v in combinations(sites,k)]:
        v=oriented[list(keep)].mean(axis=1)
        den=v.loc[(pair.discovery,'E13.5')]-v.loc[(pair.discovery,'E12.5')]
        for row in ex.itertuples():
            pred=np.clip(dy*(v.loc[(row.tissue,STAGES[row.step+1])]-v.loc[(row.tissue,STAGES[row.step])])/den,-100,100)
            if len(keep)==3:assert abs(pred-row.local_pred)<.001
            rows.append(dict(sites=','.join(map(str,keep)),count=len(keep),tissue=row.tissue,step=row.step,flag=row.flagged,observed=row.observed,predicted=pred,error=abs(pred-row.observed),zero=row.zero_error,remote=row.control_error))
    a=pd.DataFrame(rows);a.to_csv(HERE/'trajectory_prrc2b_predictions.tsv',sep='\t',index=False)
    subsets=[('all',a),('unflagged',a[~a.flag]),('omit_focal_interval',a[a.step!=2])]+[('omit_'+t,a[a.tissue!=t]) for t in sorted(a.tissue.unique())]
    out=[]
    for name,g in subsets:
        for idx,h in g.groupby('sites'):
            ag=h.groupby('tissue')[['error','zero','remote']].mean().mean()
            out.append(dict(subset=name,sites=idx,count=h['count'].iloc[0],intervals=len(h),tissues=h.tissue.nunique(),mae=ag.error,gain_zero=ag.zero-ag.error,gain_remote=ag.remote-ag.error))
    s=pd.DataFrame(out);s.to_csv(HERE/'trajectory_prrc2b_summary.tsv',sep='\t',index=False);print(s[(s.subset=='all')|(s['count']==3)].round(3).to_string(index=False))
if __name__=='__main__':main()
