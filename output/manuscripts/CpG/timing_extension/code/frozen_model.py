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
# Show estimates from the same population on each row.
grid_summary=pd.read_table(src/'coefficient_grid_summary.tsv')
stratum_order=['all','brain regions only','brain versus liver',
      'forebrain / hindbrain','forebrain / midbrain','hindbrain / midbrain',
      'forebrain / liver','hindbrain / liver','liver / midbrain']
summaries=results.set_index('stratum').loc[stratum_order]
ys=[0,1.3,2.3,4,5,6,7,8,9]
with plt.style.context('default'), plt.rc_context({'font.family':'Arial','font.size':7,'axes.labelsize':7,
                     'xtick.labelsize':6.5,'ytick.labelsize':6.5,'pdf.fonttype':42,
                     'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False}):
    fig=plt.figure(figsize=(183/25.4,118/25.4),layout='constrained')
    grid=fig.add_gridspec(2,2,width_ratios=[1.05,1],height_ratios=[2.5,1.15],hspace=.15)
    table=fig.add_subplot(grid[0,0])
    effects=fig.add_subplot(grid[0,1],sharey=table)
    table.set_ylim(9.7,-1.25)
    table.axis('off')
    for x,label,alignment in [(0,'Comparison','left'),(.67,'Genes','center'),(.90,'RNA-only MAE','center')]:
        table.text(x,-1,label,transform=table.get_yaxis_transform(),ha=alignment,va='center',weight='bold')
    table.set_title('a   External RNA prediction by tissue',loc='left',size=7,weight='bold')
    effects.set_title('Change after adding local CpG',loc='left',size=7,weight='bold')
    effects.axvline(0,color='#899598',lw=.65,ls='--')
    for y,(name,r) in zip(ys,summaries.iterrows()):
        label={'all':'All comparisons','brain regions only':'Brain regions only','brain versus liver':'Brain versus liver'}.get(name,name.replace(' / ',' – ').capitalize())
        weight='bold' if name=='all' else 'normal'
        for x,value,alignment in [(0,label,'left'),(.67,str(int(r.genes)),'center'),(.90,f'{r.RNA:.2f}','center')]:
            table.text(x,y,value,transform=table.get_yaxis_transform(),ha=alignment,va='center',weight=weight)
        effects.plot([r.lower,r.upper],[y,y],color='#285871',lw=1)
        effects.plot(r.difference,y,'D' if name=='all' else 'o',color='#285871',ms=3.5)
    effects.set(yticks=[],xlabel='Change in mean absolute error (pp)',xlim=(-.25,.25))
    effects.spines['left'].set_visible(False)
    sensitivity=fig.add_subplot(grid[1,1])
    row_labels=fig.add_subplot(grid[1,0],sharey=sensitivity)
    row_labels.axis('off')
    row_labels.set_title('b   Coefficient-grid sensitivity, 97 genes',loc='left',size=7,weight='bold')
    sensitivity.axvline(0,color='#899598',lw=.65,ls='--')
    for y,(group,step) in enumerate([('local',.05),('local',.01),('distant',.05),('distant',.01)]):
        row=grid_summary.loc[(grid_summary.model=='prior + '+group)&(grid_summary.grid_step==step)].iloc[0]
        color='#285871' if group=='local' else '#a45b23'
        row_labels.text(0,y,f'{group.title()} CpG, grid {step:.2f}',transform=row_labels.get_yaxis_transform(),va='center')
        sensitivity.plot([row.low_pp,row.high_pp],[y,y],color=color,lw=1)
        sensitivity.plot(row.difference_pp,y,'o' if group=='local' else 's',color=color,ms=3.5)
    sensitivity.set(ylim=(3.55,-.55),yticks=[],xlim=(-.025,.165),xticks=[0,.05,.10,.15],xlabel='Change in mean absolute error (pp)')
    sensitivity.spines['left'].set_visible(False)
    for ext in ['pdf','svg']:
        fig.savefig(root/('frozen_errors.'+ext))
    plt.close(fig)
