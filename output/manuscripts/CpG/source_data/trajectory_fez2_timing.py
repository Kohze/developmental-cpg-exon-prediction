"""Compare the timing of a fixed Fez2 CpG forecast across held-out tissues."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path)
archive=parser.parse_args().archive
source=root/'trajectory_fez2_timing_specimens.tsv'
if archive:
    early=pd.read_table(archive/'daily_frozen_cpg_specimens.tsv.gz').query('fid in [1298,1222]').copy()
    early['stage']='E'+early.age.astype(str)
    later=pd.read_table(root/'later_methylation.tsv.gz').query('fid in [1298,1222]').copy()
    later['stage']=later.stage.str.replace('embryonic ','E',regex=False).replace('postnatal 0 days','P0')
    v=pd.concat([early,later])
    v[v.stage.isin([f'E{x}.5' for x in range(10,17)])][['fid','tissue','stage','biosample','mean','flags']].to_csv(source,sep='\t',index=False)
v=pd.read_table(source)
assert not v.duplicated(['fid','biosample']).any()
v['stage_id']=v.stage.str.extract(r'E(\d+)').astype(int)-10
g=v.groupby(['tissue','fid','stage_id'])['mean'].agg(['count','mean'])
g=g['mean'].where(g['count']==2).unstack('stage_id').reindex(columns=range(7))
change=g.diff(axis=1).iloc[:,1:]
change.columns=range(6)
change=change.stack().rename('change').rename_axis(['tissue','fid','step']).unstack('fid')
anchor=change.loc['midbrain',2]
if archive:
    discover=pd.read_table(archive/'daily_one_discovery_per_event.tsv').query("gene=='Fez2'")
    assert len(discover)==1 and discover.iloc[0].tissue=='midbrain'
    discover.to_csv(root/'trajectory_fez2_discovery.tsv',sep='\t',index=False)
discover=pd.read_table(root/'trajectory_fez2_discovery.tsv').iloc[0]
gain=(discover.left_delta+discover.right_delta)/2
prediction=(change.div(anchor,axis=1)*gain).clip(-100,100).rename(columns={1298:'local',1222:'distant'}).reset_index()
output=[]
for series,filename in [('ENCODE','trajectory_predictions.tsv.gz'),('GSE100685','external_trajectory_predictions.tsv.gz')]:
    rna=pd.read_table(root/filename).query('fid==1298 and step<6').copy()
    test=rna.merge(prediction,on=['tissue','step'],validate='one_to_one')
    np.testing.assert_allclose(test.local,test.local_pred,atol=.001)
    np.testing.assert_allclose(test.distant,test.control_pred,atol=.001)
    prior=prediction.copy()
    prior.step+=1
    test=test.merge(prior,on=['tissue','step'],suffixes=('_same','_prior'),validate='one_to_one')
    test=test.dropna(subset=['local_prior','distant_prior']).assign(series=series)
    output.append(test[['series','tissue','step','observed','local_same','local_prior','distant_same','distant_prior']])
data=pd.concat(output,ignore_index=True)
data.to_csv(root/'trajectory_fez2_timing_comparisons.tsv',sep='\t',index=False)
summary=[]
for series,sub in data.groupby('series'):
    for tissue,frame in [('all',sub),*sub.groupby('tissue')]:
        for col in ['local_same','local_prior','distant_same','distant_prior','unchanged']:
            pred=0 if col=='unchanged' else frame[col]
            mae=(frame.observed-pred).abs().groupby(frame.tissue).mean().mean()
            summary.append(dict(series=series,tissue=tissue,intervals=len(frame),tissues=frame.tissue.nunique(),
                                model=col,error=mae))
result=pd.DataFrame(summary)
result.to_csv(root/'trajectory_fez2_timing_errors.tsv',sep='\t',index=False)
print(result.pivot(index=['series','tissue','intervals'],columns='model',values='error').round(2).to_string())
# Intersect the actual tissue/interval keys before comparing the two RNA series.
held=data.set_index(['tissue','step'])
sets=[set(held[held.series.eq(series)].index) for series in data.series.unique()]
common=held[held.index.isin(set.intersection(*sets))].reset_index()
common.to_csv(root/'trajectory_fez2_timing_shared.tsv',sep='\t',index=False)
for series,frame in common.groupby('series'):
    print(series, 'shared intervals', len(frame), {c:round((frame[c]-frame.observed).abs().groupby(frame.tissue).mean().mean(),2) for c in ['local_same','local_prior','distant_same','distant_prior']},
          'unchanged',round(frame.observed.abs().groupby(frame.tissue).mean().mean(),2))
