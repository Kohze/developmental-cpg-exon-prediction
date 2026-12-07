"""Freeze cassette-resolving RNA exchanges, then score matched local and distant methylation trajectories."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
archive = root if (root/'transcript_rank_changes.tsv.gz').exists() else root.parent/'all_switches_dec01'
stages = [f'embryonic {a}.5 days' for a in range(10,17)]
rank = pd.read_table(archive/'transcript_rank_changes.tsv.gz')
rank = rank[rank['first'].isin(stages) & rank['last'].isin(stages) & (rank.rna_n1>=2) & (rank.rna_n2>=2)].copy()
rank['day'] = rank['last'].map(stages.index)
rank = rank[rank.day-rank['first'].map(stages.index)==1]
events = pd.read_table(archive/'event_index.tsv.gz')
feature = pd.read_table(archive/'cpg_discovery_depth_matched_pairs.tsv')
eligible_events = events[events.event.isin(feature.event)]
exchange = rank.merge(eligible_events,on='gene_id')
def direction(r):
    a=set(r.route_a.split(',')); b=set(r.route_b.split(','))
    if r.old in b and r.new in a:return 1
    if r.old in a and r.new in b:return -1
    return 0
exchange['direction'] = [direction(r) for r in exchange.itertuples()]
exchange = exchange[exchange.direction!=0]
keys=['event','gene','assay','old','new','direction']
rows=[]
for key,group in exchange.groupby(keys):
    first=group.sort_values('day').drop_duplicates('tissue')
    for a,b in combinations(first.itertuples(),2):
        if a.day==b.day:continue
        rows.append(dict(zip(keys,key),t1=a.tissue,t2=b.tissue,day1=a.day,day2=b.day,ci=min(a.min_ci_gap,b.min_ci_gap)))
rna=pd.DataFrame(rows)
rna.to_csv(root/'trajectory_exchange_rna_dates.tsv',sep='\t',index=False)
early=pd.read_table(archive/'daily_frozen_cpg_specimens.tsv.gz')
early['stage']=early.age.map(lambda a:f'embryonic {a} days')
later=pd.read_table(root/'later_methylation.tsv.gz')
data=pd.concat([early,later])
data=data[data.stage.isin(stages)]
assert not data.duplicated(['fid','tissue','stage','biosample']).any()
agg=data.groupby(['fid','tissue','stage'])['mean'].agg(['mean','count'])
stage_mean=agg['mean'].where(agg['count']==2).unstack('stage').reindex(columns=stages)
diff=stage_mean.diff(axis=1).iloc[:,1:]
values={idx:row for idx,row in zip(diff.index,diff.to_numpy())}
joined=rna.merge(feature,on=['gene','event','assay'])
joined=joined[(joined.discovery!=joined.t1)&(joined.discovery!=joined.t2)].copy()
rows=[]
for r in joined.itertuples():
    record=r._asdict()
    scores=[]
    for tissue,day,other_day in [(r.t1,r.day1,r.day2),(r.t2,r.day2,r.day1)]:
        pair=[values.get((fid,tissue),np.full(6,np.nan)) for fid in [r.fid,r.fid_other]]
        both=np.isfinite(pair).all(axis=0)
        if both.sum()<3 or not (both[day-1] and both[other_day-1]):break
        aligned=[v*r.direction*r.rna_sign for v in pair]
        scores.append([(v[day-1], (v[day-1]>=v[both]-1e-8).mean(),
                        v[day-1]>0 and v[day-1]>=v[both].max()-1e-8,
                        v[day-1]-v[other_day-1],int(both.sum())) for v in aligned])
    if len(scores)!=2:continue
    for i,typ in enumerate(['local','distant']):
        record[typ+'_weakest']=min(s[i][0] for s in scores)
        record[typ+'_rank']=np.mean([s[i][1] for s in scores])
        record[typ+'_both']=all(s[i][2] for s in scores)
        record[typ+'_own_minus_swapped']=np.mean([s[i][3] for s in scores])
    record['common_intervals_min']=min(s[0][4] for s in scores)
    rows.append(record)
relaxed=pd.DataFrame(rows).drop(columns='Index')
relaxed.to_csv(root/'trajectory_exchange_partial_timing.tsv',sep='\t',index=False)
scored=relaxed.query('common_intervals_min==6').copy()
scored.to_csv(root/'trajectory_exchange_matched_timing.tsv',sep='\t',index=False)
summary=[]
for label,subset in [('complete',scored),('partial_or_complete',relaxed)]:
    for metric in ['both','rank','weakest','own_minus_swapped']:
        cols=['local_'+metric,'distant_'+metric]
        g=subset.groupby(['gene','event','t1','t2','old','new'])[cols].mean().groupby(['gene','event']).mean().groupby('gene').mean()
        diffs=(g.iloc[:,0]-g.iloc[:,1]).to_numpy()
        rng=np.random.default_rng(20261202)
        lo,hi=np.quantile(rng.choice(diffs,(10000,len(diffs))).mean(axis=1),[.025,.975])
        summary.append(dict(panel=label,metric=metric,genes=len(g),rows=len(subset),local=g.iloc[:,0].mean(),distant=g.iloc[:,1].mean(),difference=diffs.mean(),lo=lo,hi=hi))
summary=pd.DataFrame(summary)
summary.to_csv(root/'trajectory_exchange_summary.tsv',sep='\t',index=False)
print(summary.round(3).to_string(index=False))
print('RNA:',len(rna),rna.event.nunique(),rna.gene.nunique(),'held pairs',len(joined))
for name,sub in [('all',scored),('separated',scored[scored.ci>0]),('single',scored.query("feature=='single'")),('patterns',scored.query("feature!='single'"))]:
    print(name,len(sub),sub.event.nunique(),sub.gene.nunique())
    for k in ['both','rank','weakest']:
        cols=['local_'+k,'distant_'+k]
        g=sub.groupby(['gene','event','t1','t2','old','new'])[cols].mean().groupby(['gene','event']).mean().groupby('gene').mean()
        print(k,sub[cols].sum().tolist() if k=='both' else '',g.mean().round(3).tolist())
print(scored[scored.local_both][['gene','feature','positions','t1','t2','day1','day2','local_weakest','distant_both']].to_string(index=False))
