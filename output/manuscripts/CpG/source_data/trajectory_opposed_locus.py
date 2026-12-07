"""Audit per-library RNA support for opposing cumulative changes in both studies."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
A=ROOT.parent/'all_switches_dec01'
def prepare(paths):
    events=set(paths.event)
    raw=pd.concat([pd.read_table(A/p) for p in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
    raw=raw[raw.event.isin(events)].merge(pd.read_table(A/'rna_manifest.tsv')[['assay','tissue','stage','biosample','experiment_flags']],on='biosample',validate='many_to_one')
    raw=raw[raw.assay=='polyA plus RNA-seq'].rename(columns={'left_inclusion':'left_inc','right_inclusion':'right_inc','experiment_flags':'flags','biosample':'specimen'})
    raw['stage']=raw.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
    ext=pd.read_table(ROOT/'external_all_stage_counts.tsv.gz')
    ext=ext[ext.event.isin(events)].rename(columns={'sample_acc':'specimen'})
    out=[]
    for study,d in [('ENCODE',raw),('external',ext),('external canonical',ext)]:
        d=d.copy();d['study']=study
        if 'flags' not in d:d['flags']=np.nan
        for side in ['left','right']:
            if study=='ENCODE':d[side+'_total']=d.skipping+d[side+'_inc']
            if study=='external canonical':d[side+'_total']=d[side+'_skip']+d[side+'_inc']
        out.append(d[['study','event','tissue','stage','specimen','flags','left_inc','left_total','right_inc','right_total']])
    data=pd.concat(out)
    data[data.tissue.isin(['forebrain','midbrain','hindbrain','liver'])].to_csv(ROOT/'trajectory_opposed_locus_counts.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})

def main():
    d=pd.read_table(ROOT/'trajectory_opposed_paths.tsv')
    key=['gene','event','first','last','tissue_a','tissue_b']
    paths=d[d.external>=5].drop_duplicates(key)
    if ROOT.name!='source_data':prepare(paths)
    c=pd.read_table(ROOT/'trajectory_opposed_locus_counts.tsv.gz')
    c=c[c[['left_total','right_total']].min(axis=1)>=20].copy()
    for side in ['left','right']:c[side]=100*c[side+'_inc']/c[side+'_total']
    rows=[]
    for path in paths.itertuples():
        for study in c.study.unique():
            for side in ['a','b']:
                tissue=getattr(path,'tissue_'+side)
                sgn=np.sign(getattr(path,'observed_e_'+side))
                sample=c[(c.event==path.event)&(c.study==study)&(c.tissue==tissue)]
                stages=[sample[sample.stage==f'E{10+i}.5'] for i in [path.first,path.last]]
                assert all(len(s)==2 for s in stages)
                delta=np.array([sgn*(b[['left','right']].to_numpy(dtype=float)-a[['left','right']].to_numpy(dtype=float)) for (_,a),(_,b) in product(*[s.iterrows() for s in stages])])
                observed=delta.mean()*sgn
                if study!='external canonical':assert np.isclose(observed,getattr(path,'observed_'+('e' if study=='ENCODE' else 'x')+'_'+side))
                rows.append(dict(**{k:getattr(path,k) for k in key},study=study,tissue=tissue,mean_change=observed,minimum_signed_boundary=delta.min(),all_four_direction=(delta.min()>0),all_four_five=(delta.min()>=5)))
    o=pd.DataFrame(rows);o.to_csv(ROOT/'trajectory_opposed_locus_specimens.tsv',sep='\t',index=False)
    print(o.groupby(['gene','study','tissue'])[['mean_change','minimum_signed_boundary']].first().round(1))
if __name__=='__main__':main()
