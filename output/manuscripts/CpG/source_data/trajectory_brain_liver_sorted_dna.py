"""Transfer frozen brain-liver predictors to sorted E15.5 cortex on paired feature support."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path)
archive=parser.parse_args().archive
keys=['gene','event']
neural=pd.read_table(root/'trajectory_brain_liver_neural_comparisons.tsv')
selected=pd.read_table(root/'trajectory_replicated_contrast_tissue_components.tsv')
support=pd.read_table(root/'trajectory_all_tissue_differences.tsv.gz')
join=keys+['pair','step']
fids=support.merge(selected[join],on=join,validate='many_to_one')[keys+['fid']].drop_duplicates()
pairs=pd.read_table(root/'cpg_discovery_depth_matched_pairs.tsv' if (root/'cpg_discovery_depth_matched_pairs.tsv').exists() else root.parent/'all_switches_dec01/cpg_discovery_depth_matched_pairs.tsv')
f=fids.merge(pairs[keys+['fid','fid_other','rna_sign','feature']],on=keys+['fid'],validate='one_to_one').merge(neural[keys+['development_direction','sorted_mean']],on=keys,validate='many_to_one')
source=root/'trajectory_brain_liver_sorted_dna_contrasts.tsv'
if archive:
    scores=pd.read_table(archive/'daily_sorted_cortical_feature_contrasts.tsv')
    scores[scores.fid.isin(set(f.fid)|set(f.fid_other))].to_csv(source,sep='\t',index=False)
scores=pd.read_table(source).set_index('fid')
for kind,idx in [('local','fid'),('distant','fid_other')]:
    f[kind+'_depth']=f[idx].map(scores.min_depth)
    # DNA feature scores are already oriented to the discovery methylation shift.
    f[kind]=f[idx].map(scores.neuron_minus_progenitor_score)*f.rna_sign*f.development_direction
f.to_csv(root/'trajectory_brain_liver_sorted_dna_features.tsv',sep='\t',index=False)
rows=[]
for depth in [5,10]:
    eligible=f[(f.local_depth>=depth)&(f.distant_depth>=depth)&f.sorted_mean.notna()].copy()
    print('depth',depth,'paired local and distant features',len(eligible),'genes',eligible.gene.nunique())
    for col in ['local','distant']:
        eligible[col+'_direction']=(1+np.sign(eligible[col]))/2
        eligible[col+'_large']=eligible[col]>=15
    cols=['local','distant','local_direction','distant_direction','local_large','distant_large']
    gene=eligible.groupby(keys)[cols].mean().groupby('gene').mean()
    gene['direction_advantage']=gene.local_direction-gene.distant_direction
    gene['large_advantage']=gene.local_large-gene.distant_large
    if gene.empty:continue
    draws=gene.to_numpy()[np.random.default_rng(20261202).integers(len(gene),size=(10000,len(gene)))].mean(axis=1)
    for i,c in enumerate(gene):
        lo,hi=np.quantile(draws[:,i],[.025,.975])
        rows.append(dict(depth=depth,features=len(eligible),genes=len(gene),measure=c,average=gene[c].mean(),lower=lo,upper=hi))
    print(gene.round(1).to_string())
print('total features',len(f),'complete-local RNA',f[f.sorted_mean.notna()&f.local.notna()].gene.nunique())
out=pd.DataFrame(rows)
out.to_csv(root/'trajectory_brain_liver_sorted_dna_summary.tsv',sep='\t',index=False)
print(out.round(3).to_string(index=False))
# Keep the raw count audit for the strongest concordant paired single-site candidate.
if archive:
    specimens=pd.read_table(archive/'daily_sorted_cortical_cpg_specimens.tsv.gz')
    specimens[specimens.mm10.eq(17078358517)].to_csv(root/'trajectory_fez2_sorted_counts.tsv',sep='\t',index=False)
    early=pd.read_table(archive/'daily_frozen_cpg_specimens.tsv.gz').query('fid==1298').copy()
    early['stage']='E'+early.age.astype(str)
    later=pd.read_table(root/'later_methylation.tsv.gz').query('fid==1298').copy()
    later['stage']=later.stage.str.replace('embryonic ','E',regex=False).replace('postnatal 0 days','P0')
    stages=['E'+str(x+.5) for x in range(10,17)]+['P0']
    methyl=pd.concat([early,later]).query("tissue=='hindbrain' and stage in @stages").copy()
    assert not methyl.biosample.duplicated().any()
    assert methyl.groupby('stage').size().eq(2).all() and len(methyl)==16
    methyl['protection']=100-methyl['mean']  # sign -1 at the single focal CpG
    stage_mean=methyl.groupby('stage').protection.mean().reindex(stages)
    obs=pd.DataFrame({'step':range(7),'ending_stage':stages[1:],'protection_loss':-stage_mean.diff().iloc[1:].to_numpy()})
    for series,file in [('ENCODE','trajectory_predictions.tsv.gz'),('GSE100685','external_trajectory_predictions.tsv.gz')]:
        pred=pd.read_table(root/file).query("fid==1298 and tissue=='hindbrain'")
        obs=obs.merge(pred[['step','observed']].rename(columns={'observed':series}),on='step',validate='one_to_one')
    obs.to_csv(root/'trajectory_fez2_hindbrain_intervals.tsv',sep='\t',index=False)
