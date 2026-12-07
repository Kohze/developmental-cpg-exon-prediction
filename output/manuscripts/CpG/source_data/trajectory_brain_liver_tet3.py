"""Compare the replicated brain-liver exons across the six groups in GSE67245."""
from pathlib import Path
import argparse
import sys
import pandas as pd
import numpy as np

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path)
archive=parser.parse_args().archive
keys=['gene','event']
events=pd.read_table(root/'trajectory_brain_liver_neural_comparisons.tsv').dropna(subset=['development_direction'])
source=root/'trajectory_brain_liver_tet3_counts.tsv.gz'
if archive:
    cache=pd.read_table(archive/'sorted_SRP056501_all_anchor_counts.tsv.gz').merge(events[keys],on=keys)
    earlier=pd.read_table(archive/'all_switches_dec01/daily_sorted_and_tet3_rna_specimens.tsv.gz').query("study=='SRP056501'").merge(events[keys],on=keys)
    missing=earlier[~earlier.event.isin(cache.event)].drop_duplicates('event')
    if len(missing):
        sys.path.insert(0,str(archive.resolve()))
        from dnmt3b_catalytic_switches import count_study
        cache=pd.concat([cache,count_study('SRP056501',missing)],ignore_index=True)
    counts=['left_inc','left_skip','right_inc','right_skip']
    audit=earlier.merge(cache,on=keys+['external_id'],validate='one_to_one')
    assert len(audit)==len(earlier)
    for col in counts:
        np.testing.assert_array_equal(audit[col+'_x'],audit[col+'_y'])
    cache.to_csv(source,sep='\t',index=False)
d=pd.read_table(source)
groups=d.sample_title.str.extract(r'^RNAseq_(control|Bicuculin|TTX)_(scramble|shTet3)_rep([123])$')
assert groups.notna().all().all() and len(d)==26*18
d[['activity','shRNA','rep']]=groups
cols=['left','right']
for side in cols:
    den=d[side+'_inc']+d[side+'_skip']
    d[side]=100*d[side+'_inc']/den.where(den>=20)
by=d.groupby(keys+['activity','shRNA'])[cols]
assert by.size().eq(3).all()
ok=by.count().eq(3).all(axis=1).unstack().all(axis=1)
m=by.mean().unstack()
effect=m.xs('shTet3',axis=1,level=1)-m.xs('scramble',axis=1,level=1)
effect=effect[ok].reset_index().merge(events[keys+['development_direction']],on=keys,validate='many_to_one')
effect['average']=effect[cols].mean(axis=1)
effect.to_csv(root/'trajectory_brain_liver_tet3_effects.tsv',sep='\t',index=False)
print(effect.groupby('activity').agg(eligible=('event','size'),median=('average','median')))
print(effect[effect.gene.eq('Fez2')].round(2).to_string(index=False))
u=effect.pivot(index=keys,columns='activity',values=cols).dropna()
print('common support',len(u))
for condition in ['control','TTX','Bicuculin']:
    z=u.xs(condition,axis=1,level=1)
    print(condition,'absolute median',z.mean(axis=1).abs().median(),'large',z[(z.min(axis=1)>=10)|(z.max(axis=1)<=-10)].index.get_level_values(0).tolist())
