"""External prediction error with frozen leave-gene-out coefficients."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
src=root/'source_data'
rows=pd.read_table(src/'trajectory_prior_rna_rows.tsv.gz')
fits=pd.read_table(src/'trajectory_prior_rna_weights.tsv').query("training=='observed_enc'")
keys=['gene','event','pair','step']
def errors(frame):
    values={}
    for name in ['prior only','prior + local']:
        x=frame.merge(fits[fits.model==name],on='gene',validate='many_to_one')
        x['error']=(x.prior*x.rna_weight+x.local_pred_enc*x.cpg_weight-x.observed_ext).abs()
        means=x.groupby(keys).error.mean()
        for level in [3,2,1]:means=means.groupby(level=keys[:level]).mean()
        values[name]=means
    return pd.DataFrame(values)
def summary(frame):
    values=errors(frame);delta=values.iloc[:,1]-values.iloc[:,0]
    rng=np.random.default_rng(20261203)
    low,high=np.quantile(rng.choice(delta,(10000,len(delta))).mean(1),[.025,.975])
    return [len(delta),len(frame[keys].drop_duplicates()),*values.mean(),delta.mean(),low,high]
strata=[('all',rows),('brain regions only',rows[~rows.pair.str.contains('liver')]),('brain versus liver',rows[rows.pair.str.contains('liver')])]
strata.extend(list(rows.groupby('pair')))
results=pd.DataFrame([[name,*summary(sub)] for name,sub in strata],columns=['stratum','genes','intervals','RNA','RNA_plus_CpG','difference','lower','upper'])
results.to_csv(src/'frozen_model_errors.tsv',sep='\t',index=False)
e=errors(rows);e['difference']=e.iloc[:,1]-e.iloc[:,0];e.to_csv(src/'gene_errors.tsv',sep='\t')
omitted=[]
for column in ('gene','step'):
    for identifier in rows[column].unique():
        v=errors(rows.loc[rows[column]!=identifier]);omitted.append([column,identifier,(v.iloc[:,1]-v.iloc[:,0]).mean()])
pd.DataFrame(omitted,columns=['omitted_type','omitted_id','difference']).to_csv(src/'omission_errors.tsv',sep='\t',index=False)
assert np.allclose(results.loc[0,['RNA','RNA_plus_CpG']].astype(float),[7.26027688647,7.32228196340])
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.8),gridspec_kw={'width_ratios':[1.25,1]})
rr=results.iloc[3:];a.barh(range(6),rr.RNA,color='#285870');a.set_yticks(range(6),rr.stratum.str.replace(' / ','–'));a.invert_yaxis();a.set_xlabel('RNA-only mean absolute error (pp)')
for i,v in enumerate(rr.RNA):a.text(v+.08,i,f'{v:.2f}',va='center',fontsize=8)
a.set_xlim(0,rr.RNA.max()*1.16)
v=results.iloc[:3];b.axvline(0,color='.55',ls='--',lw=1)
for i,r in enumerate(v.itertuples()):b.plot([r.lower,r.upper],[i,i],color='#285870',lw=2);b.scatter(r.difference,i,color='#ac5934',zorder=3)
b.set_yticks(range(3),['All','Brain regions','Brain and liver']);b.invert_yaxis();b.set_xlabel('Change in external error (pp)')
for ax in (a,b):ax.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig(root/'frozen_errors.pdf');fig.savefig(root/'frozen_errors.svg')

