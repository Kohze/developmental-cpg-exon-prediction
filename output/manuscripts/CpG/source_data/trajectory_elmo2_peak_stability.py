"""Audit signed Elmo2 peak days from individual CpGs and every one-specimen-per-stage trajectory."""
from itertools import product,combinations
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A,STAGES,age
def main():
    pair=pd.read_table(A/'cpg_discovery_depth_matched_pairs.tsv').query('fid==542').iloc[0]
    tissues=['forebrain','midbrain'];stages=STAGES[1:7]
    dnas=pd.read_table(A/'wgbs_manifest.tsv')
    dnas=dnas[dnas.tissue.isin(tissues)&dnas.stage.map(age).isin(stages)]
    local=list(map(int,pair.positions.split(',')));distant=list(map(int,pair.positions_other.split(',')))
    def measure(r):
        path=A/'wgbs_dyads'/f'{r.file_accession}_{r.md5}.parquet'
        x=pq.read_table(path,filters=[[('chrom','=',c),('pos0','in',s),('depth','>=',5)] for c,s in [(pair.chrom,local),(pair.chrom_other,distant)]]).to_pandas()
        assert len(x)==6 and x.pos0.is_unique
        return x.assign(value=x.depth_times_pct/x.depth,tissue=r.tissue,biosample=r.biosample,stage=age(r.stage),file=r.file_accession,flags=r.experiment_flags)
    with ThreadPoolExecutor(4) as pool:dyads=pd.concat(pool.map(measure,dnas.itertuples()))
    dyads.to_csv(HERE/'trajectory_elmo2_dyads.tsv',sep='\t',index=False)
    m=dyads.pivot(index=['tissue','stage','biosample'],columns='pos0',values='value')
    vals={}
    for n in range(1,4):
        for sites in combinations(local,n):vals[','.join(map(str,sites))]=m[list(sites)].mean(axis=1)
    vals['distant']=m[distant].mean(axis=1)
    z=pd.DataFrame(vals).stack().rename('value').rename_axis(['tissue','stage','biosample','assay']).reset_index()
    allrna=pd.concat([pd.read_table(A/f) for f in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
    manifest=pd.read_table(A/'rna_manifest.tsv').query('assay==@pair.assay')
    er=allrna[allrna.event==pair.event].merge(manifest[['biosample','stage','tissue']],on='biosample',validate='one_to_one')
    er.stage=er.stage.map(age);er['assay']='ENCODE'
    xr=pd.read_table(HERE/'external_all_stage_counts.tsv.gz').query('event==@pair.event').copy();xr['assay']='external'
    xr=xr.rename(columns={'left_inc':'left_inclusion','right_inc':'right_inclusion','left_skip':'skipping','sample_acc':'biosample'})
    r=pd.concat([er,xr]);r=r[r.tissue.isin(tissues)&r.stage.isin(stages)].copy()
    for side in ['left','right']:
        den=r[side+'_inclusion']+r.skipping;assert den.min()>=20
        r[side]=100*r[side+'_inclusion']/den
    r['value']=r[['left','right']].mean(axis=1)
    z=pd.concat([z,r[z.columns]],ignore_index=True)
    z.to_csv(HERE/'trajectory_elmo2_specimens.tsv',sep='\t',index=False)
    checks=[];delta=[]
    for (t,assay),v in z.groupby(['tissue','assay']):
        p=np.stack([v.loc[v.stage==s].sort_values('biosample').value.to_numpy() for s in stages]);assert p.shape==(6,2)
        rna=assay in ['ENCODE','external'];i0=tissues.index(t)
        target=np.diff(p.mean(axis=1));direction=1 if rna else -1
        for i,val in enumerate(target):delta.append(dict(tissue=t,assay=assay,step=i+1,delta=val))
        def peak(x):
            ix=np.flatnonzero(np.isclose(abs(x),abs(x).max()))
            return int(len(ix)==1 and ix[0]==i0 and direction*x[i0]>0)
        matches=[peak(np.diff(p[np.arange(6),choices])) for choices in product(range(2),repeat=6)]
        checks.append(dict(tissue=t,assay=assay,expected_step=i0+1,mean_matches=peak(target),assigned_delta=target[i0],matching_choices=sum(matches),choices=len(matches)))
    out=pd.DataFrame(checks)
    out.to_csv(HERE/'trajectory_elmo2_peak_stability.tsv',sep='\t',index=False)
    pd.DataFrame(delta).to_csv(HERE/'trajectory_elmo2_daily_deltas.tsv',sep='\t',index=False)
    print(out.round(2).to_string(index=False))
if __name__=='__main__':main()
