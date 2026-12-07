"""Enumerate observed specimen choices for the Tcf12 interior peaks."""
from itertools import product
from trajectory_test import HERE,A,age,STAGES
import numpy as np
import pandas as pd
def main():
    prof=pd.read_table(HERE/'trajectory_excursions_profiles.tsv')
    event,=prof.loc[prof.gene=='Tcf12','event'].unique()
    m=pd.read_table(A/'rna_manifest.tsv')
    y=pd.concat([pd.read_table(A/f) for f in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
    y=y[y.event==event].merge(m[['biosample','assay','tissue','stage']],on='biosample',validate='many_to_one')
    y=y[y.assay=='polyA plus RNA-seq'].copy();y['stage']=y.stage.map(age)
    x=pd.read_table(HERE/'external_all_stage_counts.tsv.gz');x=x[x.event==event].rename(columns={'sample_acc':'biosample'}).copy()
    for side in ['left','right']:
        inc=y[side+'_inclusion'];den=inc+y.skipping;y[side]=(100*inc/den).where(den>=20)
        x[side]=(100*x[side+'_inc']/x[side+'_total']).where(x[side+'_total']>=20)
    dna=pd.read_table(HERE/'trajectory_excursions_tcf12_specimens.tsv').query('fid==185').copy()
    tables=[]
    for label,v in [('ENCODE',y),('External RNA',x),('Local CpG',dna)]:
        v=v.copy();v['value']=v.protected if label=='Local CpG' else (v.left+v.right)/2
        v['assay']=label
        tables.append(v.loc[v.tissue.isin(['hindbrain','midbrain'])&v.stage.isin(STAGES),['assay','tissue','stage','biosample','value']].dropna())
    raw=pd.concat(tables)
    raw.to_csv(HERE/'trajectory_excursions_tcf12_rna_dna.tsv',sep='\t',index=False)
    rows=[]
    for (assay,t),v in raw.groupby(['assay','tissue']):
        order=3 if t=='hindbrain' else 4
        tab=[g.value.to_numpy() for stage in STAGES for g in [v[v.stage==stage]]]
        assert all(len(q)==2 for q in tab)
        mat=np.array(list(product(*tab)))*(-1 if assay=='Local CpG' else 1)
        margin=mat[:,order]-np.maximum(mat[:,0],mat[:,-1])
        rows.append(dict(assay=assay,tissue=t,stage=STAGES[order],combinations=len(mat),same_peak=np.isclose(mat[:,order],mat.max(axis=1)).sum(),above_both=(margin>0).sum(),above_by_ten=(margin>=10).sum(),mean_peak=STAGES[np.argmax(mat.mean(axis=0))]))
    out=pd.DataFrame(rows);out.to_csv(HERE/'trajectory_excursions_tcf12_stability.tsv',sep='\t',index=False);print(out.to_string(index=False))
if __name__=='__main__':main()
