"""Compare tissue differences at all jointly measured intervals in two RNA series."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
key=['gene','event','discovery','fid','step']
cols=['observed','local_pred','control_pred']
files=['trajectory_predictions.tsv.gz','external_trajectory_predictions.tsv.gz']
a,b=[pd.read_table(root/f)[key+['tissue']+cols] for f in files]
matched=a.merge(b,on=key+['tissue'],suffixes=('_enc','_ext'),validate='one_to_one')
for name in ['local_pred','control_pred']:
    np.testing.assert_allclose(matched[name+'_enc'],matched[name+'_ext'])
data=[]
for first,second in combinations(sorted(matched.tissue.unique()),2):
    x,y=[matched[matched.tissue.eq(t)].set_index(key) for t in (first,second)]
    ids=x.index.intersection(y.index)
    kept=['observed_enc','observed_ext','local_pred_enc','control_pred_enc']
    contrasts=y.loc[ids,kept]-x.loc[ids,kept]
    data.append(contrasts.reset_index().assign(pair=first+' / '+second))
d=pd.concat(data,ignore_index=True)
d.to_csv(root/'trajectory_all_tissue_differences.tsv.gz',sep='\t',index=False)
results=[]
gene_rows=[]
rng=np.random.default_rng(20261202)
for pair,g in [('All',d),*d.groupby('pair')]:
    for subset,v in [('all',g),('ENCODE difference at least 10 pp',g[g.observed_enc.abs()>=10])]:
        if v.empty: continue
        z=v.copy()
        for col in ['local_pred_enc','control_pred_enc','observed_enc']:
            z[col+'_error']=(z[col]-z.observed_ext).abs()
        z['zero_error']=z.observed_ext.abs()
        metrics=['local_pred_enc_error','control_pred_enc_error','observed_enc_error','zero_error']
        levels=['gene','event','pair','step']
        stats=z.groupby(levels)[metrics].mean()
        for i in [3,2,1]:
            stats=stats.groupby(levels[:i]).mean()
        for baseline in metrics[1:]:
            delta=stats.iloc[:,0]-stats[baseline]
            bounds=np.quantile(rng.choice(delta.values,(10000,len(delta))).mean(1),[.025,.975])
            gene_rows.extend(dict(pair=pair,subset=subset,comparator=baseline,gene=k,difference=v) for k,v in delta.items())
            results.append(dict(pair=pair,subset=subset,comparator=baseline,genes=len(stats),feature_rows=len(z),
                                comparisons=z[levels].drop_duplicates().shape[0],local=stats.iloc[:,0].mean(),
                                baseline=stats[baseline].mean(),difference=delta.mean(),lower=bounds[0],upper=bounds[1]))
s=pd.DataFrame(results)
s.to_csv(root/'trajectory_all_tissue_difference_scores.tsv',sep='\t',index=False)
pd.DataFrame(gene_rows).to_csv(root/'trajectory_all_tissue_difference_genes.tsv.gz',sep='\t',index=False)
print(s[(s.pair=='All')|(s.comparator=='zero_error')].round(2).to_string(index=False))
# Cross-fit amplitude in external RNA. Each test gene is excluded from all coefficient estimates.
# Average feature forecasts first so each exon/pair/interval receives one prediction.
u=d.groupby(['gene','event','pair','step'])[['observed_enc','observed_ext','local_pred_enc','control_pred_enc']].mean().reset_index()
weights=np.ones(len(u))
for parent,child in [(['gene'],'event'),(['gene','event'],'pair'),(['gene','event','pair'],'step')]:
    weights/=u.groupby(parent)[child].transform('nunique').to_numpy()
geneids=u.gene.unique()
rows=[]
for name,cols in [('ENCODE RNA',['observed_enc']),('local CpG',['local_pred_enc']),('distant CpG',['control_pred_enc']),
                  ('RNA and local CpG',['observed_enc','local_pred_enc']),('RNA and distant CpG',['observed_enc','control_pred_enc'])]:
    pred=np.empty(len(u))
    x=u[cols].to_numpy()
    y=u.observed_ext.to_numpy()
    for gene in geneids:
        mask=u.gene.eq(gene).to_numpy()
        w=np.sqrt(weights[~mask])
        coeff=np.linalg.lstsq(x[~mask]*w[:,None],y[~mask]*w,rcond=None)[0]
        pred[mask]=x[mask]@coeff
        rows.append(dict(model=name,gene=gene,first_coefficient=coeff[0],second_coefficient=coeff[-1] if len(cols)>1 else np.nan))
    u[name]=pred
pd.DataFrame(rows).to_csv(root/'trajectory_all_tissue_difference_coefficients.tsv',sep='\t',index=False)
u.to_csv(root/'trajectory_all_tissue_difference_crossfit.tsv.gz',sep='\t',index=False)
for subset,v in [('all',u),('strong',u[u.observed_enc.abs()>=10])]:
    er=v[['ENCODE RNA','local CpG','distant CpG','RNA and local CpG','RNA and distant CpG']].sub(v.observed_ext,axis=0).abs()
    er['equal changes']=v.observed_ext.abs()
    for key in ['gene','event','pair','step']:er[key]=v[key]
    scores=er.groupby(['gene','event','pair']).mean(numeric_only=True).drop(columns='step').groupby(['gene','event']).mean().groupby('gene').mean()
    print(subset,scores.mean().round(3).to_dict())
    scores.to_csv(root/f'trajectory_all_tissue_difference_crossfit_{subset}.tsv',sep='\t')
