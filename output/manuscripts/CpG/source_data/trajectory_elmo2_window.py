"""Test whether Elmo2 peak-day assignment depends on the time-window boundaries."""
from itertools import product
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import A,HERE,STAGES,age

def inputs():
    pair=pd.read_table(A/'cpg_discovery_depth_matched_pairs.tsv').query('fid==542').iloc[0]
    sites=list(map(int,pair.positions.split(',')))
    rows=[]
    manifest=pd.read_table(A/'wgbs_manifest.tsv')
    for r in manifest[manifest.tissue.isin(['forebrain','midbrain'])].itertuples():
        stage=age(r.stage)
        if stage not in STAGES:continue
        d=pq.read_table(A/'wgbs_dyads'/f'{r.file_accession}_{r.md5}.parquet',filters=[('chrom','=',pair.chrom),('pos0','in',sites),('depth','>=',5)]).to_pandas().set_index('pos0')
        pct=d.depth_times_pct/d.depth
        for label,coords in [('A',[sites[0]]),('B',[sites[1]]),('C',[sites[2]]),('AB',sites[:2]),('ABC',sites)]:
            if all(site in pct for site in coords):
                rows.append([r.tissue,stage,r.biosample,label,pct.loc[coords].mean()])
    meta=pd.read_table(A/'rna_manifest.tsv').query('assay==@pair.assay')
    for name in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']:
        q=pd.read_table(A/name).query('event==@pair.event').merge(meta[['biosample','stage','tissue']],on='biosample',validate='one_to_one')
        for r in q.itertuples():
            if min(r.left_inclusion,r.right_inclusion)+r.skipping>=20:
                rows.append([r.tissue,age(r.stage),r.biosample,'ENCODE',50*(r.left_inclusion/(r.left_inclusion+r.skipping)+r.right_inclusion/(r.right_inclusion+r.skipping))])
    q=pd.read_table(HERE/'external_all_stage_counts.tsv.gz').query('event==@pair.event')
    for r in q.itertuples():
        if min(r.left_inc,r.right_inc)+r.left_skip>=20:
            assert r.left_skip==r.right_skip
            rows.append([r.tissue,r.stage,r.sample_acc,'external',50*(r.left_inc/(r.left_inc+r.left_skip)+r.right_inc/(r.right_inc+r.right_skip))])
    out=pd.DataFrame(rows,columns=['tissue','stage','specimen','feature','value'])
    return out[out.tissue.isin(['forebrain','midbrain'])&out.stage.isin(STAGES)]

def summarize(data):
    rows=[]
    for (t,feature),grp in data.groupby(['tissue','feature']):
        assert not grp.duplicated(['stage','specimen']).any()
        for window,stages in [('original',STAGES[1:7]),('embryonic',STAGES[:7]),('through_birth',STAGES)]:
            vals=[grp.loc[grp.stage==s,'value'].to_numpy() for s in stages]
            sizes=','.join(str(len(v)) for v in vals)
            if any(not len(v) for v in vals):
                rows.append(dict(tissue=t,feature=feature,window=window,stage_n=sizes));continue
            trajectories=np.array(list(product(*vals)))
            means=np.array([v.mean() for v in vals])
            sign=1 if feature in ['ENCODE','external'] else -1
            j=stages.index('E11.5' if t=='forebrain' else 'E12.5')
            delta=sign*np.diff(means)
            changes=sign*np.diff(trajectories,axis=1)
            for metric in ['largest_absolute','largest_in_direction']:
                competitors=np.delete(changes,j,axis=1);other=np.delete(delta,j)
                if metric=='largest_absolute':
                    competitors=abs(competitors);other=abs(other)
                margin=delta[j]-max(0,other.max())
                hits=changes[:,j]>np.maximum(0,competitors.max(axis=1))+1e-8
                rows.append(dict(tissue=t,feature=feature,window=window,stage_n=sizes,metric=metric,margin=margin,choices=len(hits),hits=hits.sum(),target_delta=delta[j]))
    return pd.DataFrame(rows)
if __name__=='__main__':
    data=inputs();data.to_csv(HERE/'trajectory_elmo2_window_specimens.tsv',sep='\t',index=False)
    scores=summarize(data);scores.to_csv(HERE/'trajectory_elmo2_window_scores.tsv',sep='\t',index=False)
    print(scores[scores.feature.isin(['AB','ENCODE','external'])&((scores.metric=='largest_absolute')|scores.metric.isna())].to_string(index=False))
