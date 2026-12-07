"""Transfer RNA amplitudes across disjoint tissue pairs and compare an ENCODE-only noise estimate."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--archive',type=Path)
archive=parser.parse_args().archive
keys=['gene','event','pair','step']
needed=['observed_enc','observed_ext','local_pred_enc','control_pred_enc']
u=pd.read_table(root/'trajectory_all_tissue_difference_crossfit.tsv.gz')[keys+needed]
provenance=root/'trajectory_tissue_transfer_specimens.tsv.gz'
if archive:
    features=pd.read_table(archive/'cpg_discovery_depth_matched_pairs.tsv')[['event','assay']].drop_duplicates()
    meta=pd.read_table(archive/'rna_manifest.tsv')[['biosample','assay','tissue','stage']]
    raw=pd.concat([pd.read_table(archive/f) for f in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
    raw=raw.merge(meta,on='biosample',validate='many_to_one').merge(features,on=['event','assay'],validate='many_to_one')
    raw=raw[raw.event.isin(u.event)&raw.tissue.isin(['forebrain','hindbrain','midbrain','liver'])].copy()
    raw['stage']=raw.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
    raw.to_csv(provenance,sep='\t',index=False)
raw=pd.read_table(provenance)
for side in ['left','right']:
    depth=raw[side+'_inclusion']+raw.skipping
    raw[side]=(100*raw[side+'_inclusion']/depth).where(depth>=20)
raw['usage']=(raw.left+raw.right)/2
stages=[f'E{x}.5' for x in range(10,17)]+['P0']
s=raw.groupby(['event','tissue','stage']).usage.agg(['mean','var','count']).query('count==2')
noise=np.zeros(len(u))
observed=np.zeros(len(u))
for ti in [0,1]:
    for endpoint in [0,1]:
        idx=pd.MultiIndex.from_arrays([u.event,u.pair.str.split(' / ').str[ti],(u.step+endpoint).map(dict(enumerate(stages)))])
        sample=s.loc[idx]
        noise+=sample['var'].to_numpy()/2
        observed+=((-1)**(ti+endpoint))*sample['mean'].to_numpy()
np.testing.assert_allclose(observed,u.observed_enc,atol=.00002)
u['noise']=noise
u['equal']=0.
coef=[]
for pair,targets in u.groupby('pair'):
    members=set(pair.split(' / '))
    other=[p for p in u.pair.unique() if members.isdisjoint(p.split(' / '))]
    assert len(other)==1
    for gene,target in targets.groupby('gene'):
        train=u[u.pair.eq(other[0])&u.gene.ne(gene)]
        w=1/(train.groupby('gene').event.transform('nunique')*train.groupby(['gene','event']).step.transform('size'))
        x=train.observed_enc.to_numpy()
        # Method of moments for the reliability of a mean contrast, assuming uncorrelated endpoint errors.
        reliability=np.clip(1-np.average(train.noise,weights=w)/np.average(x*x,weights=w),0,1)
        u.loc[target.index,'ENCODE only']=target.observed_enc*reliability
        row=dict(pair=pair,gene=gene,training_pair=other[0],training_genes=train.gene.nunique(),reliability=reliability)
        for label,cols in [('RNA',['observed_enc']),('RNA plus local',['observed_enc','local_pred_enc']),('RNA plus distant',['observed_enc','control_pred_enc'])]:
            fac=np.sqrt(w.to_numpy())
            coeff=np.linalg.lstsq(train[cols].to_numpy()*fac[:,None],train.observed_ext*fac,rcond=None)[0]
            u.loc[target.index,label]=target[cols].to_numpy()@coeff
            for col,c in zip(cols,coeff): row[label+' '+col]=c
        coef.append(row)
u.to_csv(root/'trajectory_tissue_transfer_predictions.tsv.gz',sep='\t',index=False)
pd.DataFrame(coef).to_csv(root/'trajectory_tissue_transfer_coefficients.tsv',sep='\t',index=False)
rows=[]
for pair,part in [('all',u),*u.groupby('pair')]:
    labels=['equal','ENCODE only','RNA','RNA plus local','RNA plus distant','observed_enc']
    err=part[labels].sub(part.observed_ext,axis=0).abs().join(part[keys])
    by=err.groupby(keys[:-1])[labels].mean().groupby(keys[:2]).mean().groupby('gene').mean()
    rows.append(dict(pair=pair,genes=len(by),observations=len(part),**by.mean().to_dict()))
out=pd.DataFrame(rows)
out.to_csv(root/'trajectory_tissue_transfer_errors.tsv',sep='\t',index=False)
print(out.round(3).to_string(index=False))
print(pd.DataFrame(coef).groupby('pair')[['reliability','RNA observed_enc']].median().round(3))
# Match cassette, predictor and interval across one liver and two neural regions.
# Each RNA comparison uses the same three measurements; average repeats before gene weighting.
from itertools import combinations
d=pd.read_table(root/'trajectory_all_tissue_differences.tsv.gz')
parts=[]
for first,second in combinations(['forebrain','hindbrain','midbrain'],2):
    trio=[first,second,'liver']
    pairs=[' / '.join(sorted(v)) for v in combinations(trio,2)]
    ids=['gene','event','fid','discovery','step']
    sub=d[d.pair.isin(pairs)].copy()
    sub=sub[sub.groupby(ids).pair.transform('nunique')==3].copy()
    sub['trio']=' / '.join(trio)
    sub['pair_type']=np.where(sub.pair.str.contains('liver'),'liver and brain','brain and brain')
    sub['equal']=sub.observed_ext.abs()
    sub['raw']=(sub.observed_ext-sub.observed_enc).abs()
    sub['local']=(sub.observed_ext-sub.local_pred_enc).abs()
    parts.append(sub)
triples=pd.concat(parts)
triples.to_csv(root/'trajectory_tissue_transfer_trios.tsv.gz',sep='\t',index=False)
levels=['gene','event','step','trio','pair_type']
v=triples.groupby(levels)[['equal','raw','local']].mean()
for col in ['trio','step','event']:
    levels.remove(col)
    v=v.groupby(levels).mean()
v.to_csv(root/'trajectory_tissue_transfer_trio_genes.tsv',sep='\t')
print('matched trio exon intervals:',len(triples[['event','step']].drop_duplicates()))
print(v.groupby('pair_type').agg(['mean','count']).round(2))
relative=(v.raw-v.equal).unstack('pair_type')
relative['liver minus neural']=relative['liver and brain']-relative['brain and brain']
weights=np.random.default_rng(20261202).multinomial(len(relative),np.full(len(relative),1/len(relative)),size=20000)/len(relative)
limits=np.quantile(weights@relative.to_numpy(),[.025,.975],axis=0)
summary=pd.DataFrame({'effect':relative.mean(),'lower':limits[0],'upper':limits[1]})
summary.to_csv(root/'trajectory_tissue_transfer_trio_intervals.tsv',sep='\t')
print(summary.round(2))
# Match absolute ENCODE RNA change within a trio before using external outcomes.
ids=['gene','event','fid','discovery','step','trio']
j=triples[triples.pair_type.eq('liver and brain')].merge(triples[triples.pair_type.eq('brain and brain')],on=ids,suffixes=('_l','_b'),validate='many_to_one')
rows=[]
for tolerance in [1,2,5]:
    sub=j[(j.observed_enc_l.abs()-j.observed_enc_b.abs()).abs()<=tolerance].copy()
    sub['gap']=sub.raw_l-sub.equal_l-sub.raw_b+sub.equal_b
    gene=sub.groupby(['gene','event','step','trio']).gap.mean().groupby(['gene','event','step']).mean().groupby(['gene','event']).mean().groupby('gene').mean()
    ci=np.quantile(np.random.default_rng(42).choice(gene.to_numpy(),(20000,len(gene))).mean(1),[.025,.975])
    rows.append(dict(tolerance=tolerance,genes=len(gene),comparisons=len(sub),difference=gene.mean(),lower=ci[0],upper=ci[1]))
pd.DataFrame(rows).to_csv(root/'trajectory_tissue_transfer_matched_amplitude.tsv',sep='\t',index=False)
