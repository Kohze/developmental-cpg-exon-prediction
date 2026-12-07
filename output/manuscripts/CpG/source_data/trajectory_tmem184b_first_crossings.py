"""Compute exact cutoff ranges for a first threshold crossing or a local upward recrossing."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
event,=pd.read_table(root/'trajectory_exchange_matched_timing.tsv').query("gene=='Tmem184b'").event.unique()
rna=pd.read_table(root/'trajectory_exchange_junction_specimens.tsv.gz').query('event==@event').copy()
ld=rna.left_inc+rna.skipping
rd=rna.right_inc+rna.skipping
rna['value']=(50*(rna.left_inc/ld+rna.right_inc/rd)).where((ld>=20)&(rd>=20))
pos,=pd.read_table(root/'trajectory_tmem184b_region_timing.tsv').query("direction=='gain' and early_rank==1").pos0
dna=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz').query('pos0==@pos').assign(series='WGBS',value=lambda g:g.meth)
d=pd.concat([rna,dna]).dropna(subset=['value'])
rows=[]
for tissue,target in [('forebrain',14.5),('midbrain',13.5),('hindbrain',13.5)]:
    for series,g in d[d.tissue.eq(tissue)].groupby('series'):
        stages=[f'E{age:.1f}' for age in np.arange(10.5,target+1)]
        values=[g.loc[g.stage.eq(stage),'value'].to_numpy() for stage in stages]
        assert all(len(v) in [1,2] for v in values)
        for level in ['stage means','every specimen']:
            groups=values if level=='every specimen' else [np.array([np.mean(v)]) for v in values]
            for start in range(len(stages)-1):
                lower=max(v.max() for v in groups[start:-1])
                upper=groups[-1].min()
                rows.append(dict(tissue=tissue,series=series,level=level,first_examined=stages[start],target=stages[-1],
                                 immediately_preceding=start==len(stages)-2,lower_exclusive=lower,
                                 upper_inclusive=upper,feasible=upper>lower))
out=pd.DataFrame(rows)
out.to_csv(root/'trajectory_tmem184b_first_crossings.tsv',sep='\t',index=False)
for subset in [out[out.first_examined.eq('E10.5')],out[out.immediately_preceding]]:
    for assay,g in subset.groupby(subset.series.eq('WGBS').map({True:'DNA',False:'RNA'})):
        print(assay,g.groupby('level').agg(lower=('lower_exclusive','max'),upper=('upper_inclusive','min')).round(2))
