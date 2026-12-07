"""Transfer the two-CpG stage-mean rule to non-training tissues without refitting."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

root=Path(__file__).resolve().parent
cache=root/'trajectory_tmem184b_loss_site_specimens.tsv'
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path)
archive=parser.parse_args().archive
if archive:
    manifest=pd.read_table(archive/'wgbs_manifest.tsv')
    manifest=manifest[manifest.stage.str.fullmatch(r'embryonic 1[0-6]\.5 days')]
    def load(row):
        df=pq.read_table(archive/'wgbs_dyads'/f'{row.file_accession}_{row.md5}.parquet',
                         columns=['depth','depth_times_pct'],filters=[('chrom','=','chr15'),('pos0','=',79342242)]).to_pandas()
        assert len(df)<=1
        depth=int(df.depth.iloc[0]) if len(df) else 0
        return dict(biosample=row.biosample,accession=row.file_accession,loss_depth=depth,
                    loss_protection=df.depth_times_pct.iloc[0]/depth if depth else np.nan)
    with ThreadPoolExecutor(4) as pool:
        pd.DataFrame(pool.map(load,manifest.itertuples())).to_csv(cache,sep='\t',index=False)
d=pd.read_table(root/'trajectory_tmem184b_tissue_dna.tsv').merge(pd.read_table(cache),on=['biosample','accession'],validate='one_to_one')
d=d.query('depth>=5 and loss_depth>=5').copy()
fits=pd.read_table(root/'trajectory_tmem184b_paired_cutoffs.tsv').query("level=='stage means'")
fit,=fits[fits.best_train].itertuples()
r_cut,=pd.read_table(root/'trajectory_exchange_tmem184b_threshold_specimens.tsv').cutoff.unique()
d['score']=fit.weight*d.protection+(1-fit.weight)*(100-d.loss_protection)
d['gain']=d.protection
d['loss']=100-d.loss_protection
keys=['tissue','stage']
v=d.groupby(keys).agg(score=('score','mean'),gain=('gain','mean'),loss=('loss','mean'),dna_n=('score','size')).reset_index()
r=pd.read_table(root/'trajectory_tmem184b_tissue_stages.tsv').query("series=='ENCODE' and rna_n>=2")
v=v[v.dna_n>=2].merge(r[keys+['rna','rna_n']],on=keys,validate='one_to_one')
v['day']=v.stage.str.slice(1).astype(float)
v['rna_positive']=v.rna>=r_cut
for key,cut in [('score',fit.cutoff),('gain',fits[fits.weight.eq(1)].cutoff.item()),('loss',fits[fits.weight.eq(0)].cutoff.item())]:
    v[key+'_positive']=v[key]>=cut
v.to_csv(root/'trajectory_tmem184b_paired_tissue_stages.tsv',sep='\t',index=False)
other=v[~v.tissue.isin(['forebrain','hindbrain','midbrain'])]
print(other.groupby('tissue').agg(stages=('day','size'),rna=('rna_positive','sum'),joint=('score_positive','sum'),gain=('gain_positive','sum'),loss=('loss_positive','sum')))
before=other.assign(day=other.day+1)
pairs=other.merge(before,on=['tissue','day'],suffixes=('','_prior'),validate='one_to_one')
for key in ['rna','score','gain','loss']:
    pairs[key+'_cross']=pairs[key+'_positive']&~pairs[key+'_positive_prior']
pairs.to_csv(root/'trajectory_tmem184b_paired_tissue_intervals.tsv',sep='\t',index=False)
print('intervals',len(pairs));print(pairs[pairs.score_cross|pairs.rna_cross][['tissue','stage','score_prior','score','rna_prior','rna']].round(2).to_string(index=False))
