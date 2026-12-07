"""Compare crossing dates and fastest one-day changes over every observed specimen choice."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

def run(root):
    hit = pd.read_table(root/'trajectory_exchange_matched_timing.tsv').query("gene=='Tmem184b'")
    event, = hit.event.unique()
    rna = pd.read_table(root/'trajectory_exchange_junction_specimens.tsv.gz')
    rna = rna[(rna.event == event) & (rna.left_inc+rna.skipping>=20) & (rna.right_inc+rna.skipping>=20)].copy()
    rna['value'] = 50*(rna.left_inc/(rna.left_inc+rna.skipping) + rna.right_inc/(rna.right_inc+rna.skipping))
    dna = pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz')
    ranking = pd.read_table(root/'trajectory_tmem184b_region_timing.tsv')
    pos, = ranking.query("direction=='gain' and early_rank==1").pos0
    dna = dna[dna.pos0==pos].assign(series='WGBS',value=lambda d:d.meth)
    stages = [f'E{i}.5' for i in range(10,17)]
    records = []
    for (series,tissue), g in pd.concat([rna,dna]).groupby(['series','tissue']):
        if tissue not in ['hindbrain','midbrain','forebrain']:
            continue
        profiles = [g.loc[g.stage==stage,'value'].to_numpy() for stage in stages]
        assert all(len(p) in (1,2) and np.isfinite(p).all() for p in profiles)
        delta = np.diff(np.array(list(product(*profiles))),axis=1)
        means = np.diff([np.mean(p) for p in profiles])
        fastest = np.isclose(delta,delta.max(axis=1,keepdims=True),rtol=0,atol=1e-8)
        for i in range(6):
            records.append(dict(series=series,tissue=tissue,start=stages[i],end=stages[i+1],
                                mean_change=means[i],mean_rank=1+(means>means[i]+1e-8).sum(),
                                peak_choices=fastest[:,i].sum(),unique_peak_choices=(fastest[:,i] & (fastest.sum(axis=1)==1)).sum(),
                                total_choices=len(delta)))
    result = pd.DataFrame(records)
    result.to_csv(root/'trajectory_tmem184b_peak_choices.tsv',sep='\t',index=False)
    print(result[(result.mean_rank==1)|((result.end=='E14.5')&(result.tissue=='forebrain'))].round(2).to_string(index=False))
if __name__=='__main__':
    run(Path(__file__).resolve().parent)
