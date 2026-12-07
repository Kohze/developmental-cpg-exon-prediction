"""Audit tissue-pair forecasts on fixed strain and discovery-disjoint developmental stages."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
stages=[f'E{day}.5' for day in range(10,17)]+['P0']
provenance=pd.read_table(root/'trajectory_strain_endpoints.tsv')
groups=provenance.groupby(['tissue','stage'])
assert groups.strain.nunique().eq(1).all() and groups.biosample.nunique().eq(2).all()
strain=groups.strain.first().to_dict()
pairs=root/'cpg_discovery_depth_matched_pairs.tsv'
if not pairs.exists():pairs=root.parent/'all_switches_dec01'/pairs.name
d=pd.read_table(root/'trajectory_all_tissue_differences.tsv.gz').merge(
    pd.read_table(pairs)[['fid','discovery','first','last']],on=['fid','discovery'],validate='many_to_one')
levels=['gene','event','pair','step']
same=[];disjoint=[]
for row in d.itertuples():
    a,b=row.pair.split(' / ')
    dates=stages[row.step:row.step+2]
    calibration=[f'E{row.first}',f'E{row.last}']
    labels=[strain[(t,stage)] for t in (a,b) for stage in dates]
    labels.extend(strain[(row.discovery,stage)] for stage in calibration)
    same.append(len(set(labels))==1)
    disjoint.append(set(dates).isdisjoint(calibration))
d['same_strain']=same
d['disjoint_dates']=disjoint
def summarize(subset):
    # Error is scored per frozen feature. Direction uses the mean forecast per exon/pair/interval.
    z=subset.copy()
    for label,col in [('local','local_pred_enc'),('distant','control_pred_enc'),('rna','observed_enc')]:
        z[label+'_error']=(z[col]-z.observed_ext).abs()
    z['equal_error']=z.observed_ext.abs()
    v=z.groupby(levels).mean(numeric_only=True)
    for label,col in [('local','local_pred_enc'),('distant','control_pred_enc'),('rna','observed_enc')]:
        v[label+'_agreement']=(1+np.sign(v[col]*v.observed_ext))/2
    v['local_minus_equal']=v.local_error-v.equal_error
    v['local_minus_distant']=v.local_error-v.distant_error
    cols=['local_error','distant_error','rna_error','equal_error','local_agreement','distant_agreement','rna_agreement',
          'local_minus_equal','local_minus_distant']
    gene=v[cols].groupby(levels[:3]).mean().groupby(levels[:2]).mean().groupby('gene').mean()
    w=np.random.default_rng(20261202).multinomial(len(gene),np.full(len(gene),1/len(gene)),size=10000)/len(gene)
    cis=np.quantile(w@gene.to_numpy(),[.025,.975],axis=0)
    out=pd.DataFrame({'value':gene.mean(),'lower':cis[0],'upper':cis[1]}).rename_axis('measure').reset_index()
    strong=v[v.observed_enc.mul(v.observed_ext).gt(0)&v.observed_enc.abs().ge(15)&v.observed_ext.abs().ge(15)].reset_index()
    return out.assign(genes=len(gene),comparisons=len(v),features=len(z),strong=len(strong),strong_liver=strong.pair.str.contains('liver').sum()),strong[levels]
results=[];strong_rows=[]
for label,sub in [('all',d),('same strain',d[d.same_strain]),('same strain, disjoint dates',d[d.same_strain&d.disjoint_dates])]:
    stats,cases=summarize(sub)
    results.append(stats.assign(subset=label))
    strong_rows.append(cases.assign(subset=label))
out=pd.concat(results,ignore_index=True)
out.to_csv(root/'trajectory_strain_tissue_pair_scores.tsv',sep='\t',index=False)
pd.concat(strong_rows).to_csv(root/'trajectory_strain_tissue_pair_large_changes.tsv',sep='\t',index=False)
print(out.pivot(index=['subset','genes','comparisons','features','strong','strong_liver'],columns='measure',values='value').round(3).to_string())
print(out[out.measure.eq('local_minus_equal')].round(3).to_string(index=False))

v=d[d.same_strain].copy()
v['relation']=np.where(v['first'].eq(v.step+10.5),'same interval',np.where(v.disjoint_dates,'disjoint','adjacent'))
assert v.groupby(levels).relation.nunique().max()==1
v=v.drop_duplicates(levels)
v['large']=(v.observed_enc*v.observed_ext>0)&(v.observed_ext.abs()>=15)&(v.observed_enc.abs()>=15)
v.groupby('relation').large.agg(['size','sum']).rename(columns={'size':'eligible','sum':'replicated'}).to_csv(root/'trajectory_strain_tissue_pair_dates.tsv',sep='\t')

rare=pd.concat(strong_rows).query("subset=='same strain, disjoint dates'")
details=d[d.same_strain & d.disjoint_dates].merge(rare[levels],on=levels,validate='many_to_one')
details=details.merge(pd.read_table(pairs)[['fid','feature','chrom','positions','signs']],on='fid',validate='many_to_one')
details.to_csv(root/'trajectory_strain_tissue_pair_disjoint_features.tsv',sep='\t',index=False)
