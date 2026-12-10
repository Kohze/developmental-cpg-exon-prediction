"""Independent audit of calendar-locked CpG additions to the fixed, unscaled RNA predictor."""
from pathlib import Path
import argparse
from itertools import product
import numpy as np
import pandas as pd
ap=argparse.ArgumentParser()
ap.add_argument("--source",type=Path,default=Path(__file__).parent)
p=ap.parse_args().source
source=p
all_rows=pd.read_table(source/'calendar_contrasts.tsv.gz')
published=pd.read_table(source/'calendar_predictions.tsv.gz')
pairs=pd.read_table(source/'early_disjoint_pairs.tsv')
pair_ids=pd.Index(sorted(pairs.pair_id.unique()))
assert len(pairs)==2*len(pair_ids) and pairs.gene_id.is_unique
selected=published.query('training=="past" and stable and timing=="lag"')
d=pairs.drop(columns=['gene_start0','gene_end0']).merge(
    pd.read_table(Path(__file__).parent/'event_gene_limits.tsv.gz'),
    on='gene_id',validate='one_to_one')
d['distance_to_nearest_cassette_base']=np.maximum.reduce([d.start-d.pos0,d.pos0-d.end+1,np.zeros(len(d),int)])
d['inside_gene']=(d.pos0>=d.gene_start0)&(d.pos0<d.gene_end0);d['in_earlier_DNA_test']=d.gene_id.isin(selected.gene_id)
d[['gene_id','gene','chrom','start','end','pos0','gene_start0','gene_end0','observable_sites','distance_to_nearest_cassette_base','inside_gene','in_earlier_DNA_test']].to_csv(p/'selected_distances.tsv',sep='\t',index=False)
assert int(d.in_earlier_DNA_test.sum())==selected.gene_id.nunique()
def weight(frame):
 return (1/frame.groupby(['gene_id','tissue_pair']).gene_id.transform('size')/
         frame.groupby('gene_id').tissue_pair.transform('nunique')).to_numpy()
def costs(train,feature,grid):
 weights=weight(train);x=train.prior.values;y=train.fetal_y.values
 da=train.ha.values;db=train.hb.values;dna=train[feature].values
 obs=np.zeros((len(pair_ids),len(grid)))
 # Independent selection of the middle-age replicate for the earlier and later RNA
 # contrasts, separately in each of two tissues. The sixteen combinations are exhaustive.
 shift=[a*da+b*db for a,b in product([-1,1],repeat=2)]
 for j,beta in enumerate(grid):
  losses=np.zeros(len(y))
  for s1,s2 in product(shift,repeat=2):
   losses+=np.abs(y+s2-(x+s1)-beta*dna)
  np.add.at(obs[:,j],pair_ids.get_indexer(train.pair_id),weights*losses/16)
 return obs
grid=np.array(sorted(np.arange(-20,21)/20,key=lambda b:(abs(b),b)))
rng=np.random.default_rng(20261209)
reps=2000
B=np.vstack([np.ones(len(pair_ids),int),rng.multinomial(len(pair_ids),np.full(len(pair_ids),1/len(pair_ids)),size=reps)])
summ=[];folds=[];scoring=[]
for clock in ['lag','current']:
 score=published.query('training=="past" and stable and timing==@clock').copy()
 score['w']=weight(score);sidx=pair_ids.get_indexer(score.pair_id)
 den=B@np.bincount(sidx,weights=score.w,minlength=len(pair_ids))
 totals={}
 for mode in ['equal','unscaled','local','dist']:
  totals[mode]=np.zeros(len(B))
 for age,sv in score.groupby('start'):
  train=all_rows[all_rows.start+1<=age].dropna(subset=['ha','hb','fetal_y','prior',clock+'_local',clock+'_dist'])
  sidx=pair_ids.get_indexer(sv.pair_id)
  assert (sidx>=0).all()
  w=sv.w.values;wy=B[:,sidx]*w
  x,y=sv.prior.values,sv.atlas_y.values
  totals['unscaled']+=wy@np.abs(y-x);totals['equal']+=wy@np.abs(y)
  for mode in ['local','dist']:
   feature=clock+'_'+mode;loss=costs(train,feature,grid)
   foldloss=B@loss
   for sid in np.unique(sidx):
    # Withhold the entire matched pair, including all bootstrap copies.
    loss_loo=foldloss-B[:,sid,None]*loss[sid]
    best=(loss_loo<=loss_loo.min(axis=1,keepdims=True)+1e-10).argmax(axis=1)
    beta=grid[best]
    ix=np.flatnonzero(sidx==sid);xx=x[ix][None,:];zz=sv[feature].values[ix][None,:]
    estimates=xx+beta[:,None]*zz
    totals[mode]+=(wy[:,ix]*np.abs(estimates-y[ix])).sum(axis=1)
    folds.append((clock,age,pair_ids[sid],mode,beta[0],len(train[train.pair_id.ne(pair_ids[sid])])))
    for i,err in zip(ix,estimates[0]-y[ix]):scoring.append((clock,age,sv.iloc[i].gene_id,sv.iloc[i].tissue_pair,mode,err))
 for mode in totals:totals[mode]/=den
 check=published.query('training=="past" and stable and timing==@clock')
 np.testing.assert_allclose((np.abs(check.atlas_y-check.prior)*weight(check)).sum()/check.gene_id.nunique(),totals['unscaled'][0])
 for a,b in [('local','unscaled'),('dist','unscaled'),('local','dist'),('local','equal')]:
  diff=totals[a]-totals[b]
  summ.append((clock,len(score),score.gene_id.nunique(),score.pair_id.nunique(),a,b,totals[a][0],totals[b][0],diff[0],*np.quantile(diff[1:],[.025,.975])))
result=pd.DataFrame(summ,columns=['clock','rows','genes','clusters','rule','comparator','mae','comparator_mae','difference','low','high'])
result.to_csv(p/'fixed_rna_additions.tsv',sep='\t',index=False);print(result.round(4).to_string(index=False),flush=True)
pd.DataFrame(folds,columns=['clock','age','held_pair','rule','dna_weight','train_n']).to_csv(p/'fixed_rna_folds.tsv',sep='\t',index=False)
pd.DataFrame(scoring,columns=['clock','age','gene_id','tissue_pair','rule','prediction_minus_target']).to_csv(p/'fixed_rna_scoring.tsv',sep='\t',index=False)
