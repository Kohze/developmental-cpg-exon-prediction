"""Repeat the two-tissue CpG selection in consecutive chr15 windows and on alternative days."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

START=79363657-25000
WIDTH=79363678+25000-START+1
TISSUES=['hindbrain','midbrain','forebrain']

def load(root):
    archive=root.parent/'all_switches_dec01'
    manifest=pd.read_table(archive/'wgbs_manifest.tsv')
    stages=[f'embryonic {a}.5 days' for a in range(10,17)]
    selected=manifest[manifest.tissue.isin(TISSUES)&manifest.stage.isin(stages)].copy()
    selected['t']=selected.tissue.map(TISSUES.index)
    selected=selected.sort_values(['t','stage','biosample'])
    assert len(selected)==42 and selected.groupby(['tissue','stage']).size().eq(2).all()
    def read(row):
        f=archive/'wgbs_dyads'/f'{row.file_accession}_{row.md5}.parquet'
        v=pq.read_table(f,filters=[('chrom','=','chr15'),('depth','>=',5)],columns=['pos0','depth','depth_times_pct']).to_pandas().set_index('pos0')
        assert v.index.is_unique
        return (v.depth_times_pct/v.depth).rename(row.biosample)
    with ThreadPoolExecutor(4) as pool:
        x=pd.concat(pool.map(read,selected.itertuples()),axis=1,join='inner').sort_index()
    return x

def run(root):
    matrix=load(root)
    rows=[]
    for bin_id,g in matrix.groupby((matrix.index.to_numpy()-START)//WIDTH):
        start=START+int(bin_id)*WIDTH
        if start<0 or start+WIDTH>104043685:continue
        means=g.to_numpy().reshape(-1,3,7,2).mean(axis=3)
        delta=np.diff(means,axis=2)
        for day in range(5):
            for sign in [1,-1]:
                shifts=sign*delta
                peak=(shifts>=shifts.max(axis=2,keepdims=True)-1e-8)&(shifts>0)
                shared=np.where(peak[:,0,day]&peak[:,1,day])[0]
                record=dict(start=start,complete=len(g),early_day=day+11,direction=sign,two_peaks=len(shared))
                if len(shared):
                    score=shifts[shared,:2,day].min(axis=1)
                    # Stable genomic order breaks exact training ties without using forebrain.
                    i=shared[score.argmax()]
                    h=shifts[i,2]
                    record.update(pos0=g.index[i],min_early=score.max(),forebrain_change=h[day+1],forebrain_peak=peak[i,2,day+1],weakest=min(score.max(),h[day+1]),training_ties=sum(score==score.max()))
                rows.append(record)
    out=pd.DataFrame(rows)
    out.to_csv(root/'trajectory_tmem184b_chromosome_windows.tsv.gz',sep='\t',index=False)
    print(out[out.start.eq(START)].round(2).to_string(index=False))
if __name__=='__main__':run(Path(__file__).resolve().parent)
