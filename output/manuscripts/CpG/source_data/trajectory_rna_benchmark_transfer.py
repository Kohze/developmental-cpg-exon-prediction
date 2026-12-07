"""Estimate incremental CpG information after measuring the same RNA change in another cohort."""
from trajectory_rna_benchmark import R
import numpy as np
import pandas as pd
def run():
    d=pd.read_table(R/'trajectory_rna_benchmark_canonical_intervals.tsv.gz')
    d['w']=1.
    # Equal weight at each level, including multiple DNA features for the same RNA observation.
    for levels in [['gene','event','tissue','step'],['gene','event','tissue'],['gene','event'],['gene']]:
        d.w/=d.groupby(levels).w.transform('sum')
    assert np.allclose(d.groupby('gene').w.sum(),1)
    models={'RNA':['rna'],'RNA_local':['rna','local'],'RNA_distant':['rna','distant'],'local':['local'],'distant':['distant']}
    folds=[];rows=[]
    for gene,v in d.groupby('gene'):
        train=d[d.gene!=gene];w=np.sqrt(train.w.to_numpy())
        for m,cols in models.items():
            coef=np.linalg.lstsq(train[cols].to_numpy()*w[:,None],train.target*w,rcond=None)[0]
            y=v[cols].to_numpy()@coef
            folds.append(dict(gene=gene,model=m,**dict(zip(cols,coef))))
            for subset,h in [('all',np.ones(len(v),bool)),('ENCODE_robust_switch',v.strong_e.to_numpy()),('unflagged',~(v.flagged_e|v.flagged_x).to_numpy())]:
                if h.any():
                    z=v[h].copy()
                    z['err']=abs(y[h]-z.target);z['sq']=(y[h]-z.target)**2
                    means=z.groupby(['event','tissue','step'])[['err','sq']].mean().groupby(['event','tissue']).mean().groupby('event').mean().mean()
                    rows.append(dict(gene=gene,subset=subset,model=m,mae=means.err,mse=means.sq))
    g=pd.DataFrame(rows);g.to_csv(R/'trajectory_rna_benchmark_transfer_genes.tsv',sep='\t',index=False)
    pd.DataFrame(folds).to_csv(R/'trajectory_rna_benchmark_transfer_coefficients.tsv',sep='\t',index=False)
    summ=[]
    for subset,v in g.groupby('subset'):
        for metric in ['mae','mse']:
            p=v.pivot(index='gene',columns='model',values=metric);rng=np.random.default_rng(21675)
            for m,ref in [('RNA_local','RNA'),('RNA_distant','RNA'),('RNA_local','RNA_distant'),('local','distant')]:
                dif=(p[m]-p[ref]).to_numpy();lo,hi=np.quantile(rng.choice(dif,(5000,len(dif))).mean(1),[.025,.975])
                summ.append(dict(subset=subset,metric=metric,model=m,baseline=ref,genes=len(p),estimate=p[m].mean(),comparator=p[ref].mean(),difference=dif.mean(),lo=lo,hi=hi))
    out=pd.DataFrame(summ);out.to_csv(R/'trajectory_rna_benchmark_transfer_summary.tsv',sep='\t',index=False);print(out.query("metric=='mae'").round(4).to_string(index=False))
if __name__=='__main__':run()
