"""Reconstruct Dync1i2 stage profiles independently of the liver contrast."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path)
archive=parser.parse_args().archive
stages=[f'E{d}.5' for d in range(10,17)]+['P0']
rna_file=root/'trajectory_dync1i2_junction_counts.tsv'
dna_file=root/'trajectory_dync1i2_methylation.tsv'
if archive:
    ev=pd.read_table(root/'trajectory_strain_tissue_pair_disjoint_features.tsv').event.unique()
    assert len(ev)==1
    rna=pd.concat([pd.read_table(archive/name).query('event in @ev') for name in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
    manifest=pd.read_table(archive/'rna_manifest.tsv').query("assay=='polyA plus RNA-seq'")
    rna=rna.merge(manifest[['tissue','stage','biosample']],on='biosample',validate='many_to_one')
    rna=rna.rename(columns={'left_inclusion':'left_inc','right_inclusion':'right_inc','biosample':'specimen'}).assign(series='ENCODE')
    for s in ['left','right']:
        rna[s+'_skip']=rna.skipping
        rna[s+'_total']=rna[s+'_inc']+rna.skipping
    ext=pd.read_table(root/'external_all_stage_counts.tsv.gz').query('event in @ev').rename(columns={'sample_acc':'specimen'}).assign(series='GSE100685')
    use=['series','specimen','tissue','stage']+[s+'_'+c for s in ['left','right'] for c in ['inc','skip','total']]
    rna=pd.concat([rna[use],ext[use]])
    rna['stage']=rna.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
    rna[rna.stage.isin(stages)].to_csv(rna_file,sep='\t',index=False)
    early=pd.read_table(archive/'daily_frozen_cpg_specimens.tsv.gz').query('fid in [165,170,198,180]').copy()
    early['stage']='E'+early.age.astype(str)
    later=pd.read_table(root/'later_methylation.tsv.gz').query('fid in [165,170,198,180]').copy()
    later['stage']=later.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
    dna=pd.concat([early,later])
    dna[dna.stage.isin(stages)][['fid','biosample','tissue','stage','mean','count','flags']].to_csv(dna_file,sep='\t',index=False)
rna=pd.read_table(rna_file)
assert not rna.duplicated(['series','specimen']).any()
all_values=[]
for rule in ['all','canonical']:
    boundaries=[]
    for s in ['left','right']:
        denom=rna[s+'_total'] if rule=='all' else rna[s+'_inc']+rna[s+'_skip']
        boundaries.append((100*rna[s+'_inc']/denom).where(denom>=20))
    z=rna.assign(value=(boundaries[0]+boundaries[1])/2)
    if rule=='canonical':z=z[z.series.ne('ENCODE')].assign(series='GSE100685 canonical')
    all_values.append(z)
dna=pd.read_table(dna_file)
assert not dna.duplicated(['fid','biosample']).any()
all_values.append(dna.assign(series=dna.fid.map({165:'single',170:'triplet',198:'distant single',180:'distant triplet'}),value=dna['mean']))
d=pd.concat(all_values)
g=d.groupby(['series','tissue','stage']).value.agg(['mean','count'])
v=g['mean'].where(g['count'].eq(2)).unstack().reindex(columns=stages)
delta=v.diff(axis=1).iloc[:,1:].stack().rename('change').rename_axis(['series','tissue','end']).unstack('series')
delta.to_csv(root/'trajectory_dync1i2_intervals.tsv',sep='\t')
v.to_csv(root/'trajectory_dync1i2_stages.tsv',sep='\t')
print(delta.loc[['forebrain','hindbrain','midbrain']].round(1).to_string())
