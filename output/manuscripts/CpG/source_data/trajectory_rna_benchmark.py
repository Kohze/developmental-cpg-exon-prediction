"""Same-support RNA and DNA benchmarks for fetal tissue and interval specificity."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent
key=['gene','event','fid','tissue','step']
preds=['rna','local','distant','zero']
def corr(x,y):
    a=x-x.mean();b=y-y.mean();scale=np.linalg.norm(a)*np.linalg.norm(b)
    return (a@b)/scale if scale>1e-10 else 0
def peak(x,y):
    a=np.isclose(abs(x),abs(x).max());b=np.isclose(abs(y),abs(y).max())
    return ((a&b)&(np.sign(x)==np.sign(y))&(x!=0)).sum()/(a.sum()*b.sum())
def calc(y,x):
    return {'error':np.mean(abs(y-x)),'shape':corr(x,y),'peak':peak(x,y)}
def summarize(d,keys,metrics,label):
    # Equal weight within feature, tissue (or pair), event and gene, successively.
    cols=[m+'_'+v for m in metrics for v in preds]
    g=d.groupby(['gene','event',*keys])[cols].mean().groupby(['gene','event']).mean().groupby('gene').mean()
    rng=np.random.default_rng(20261202);ix=rng.integers(len(g),size=(5000,len(g)))
    rows=[]
    for m in metrics:
        r={v:g[m+'_'+v].to_numpy() for v in preds}
        for v,a in {**r,'local_minus_distant':r['local']-r['distant'],'rna_minus_local':r['rna']-r['local']}.items():
            lo,hi=np.quantile(a[ix].mean(1),[.025,.975])
            rows.append(dict(group=label,genes=len(g),rows=len(d),metric=m,source=v,mean=a.mean(),lo=lo,hi=hi))
    return rows
def matched_denominators():
    raw=pd.read_table(R/'external_all_stage_counts.tsv.gz')
    assert raw.left_skip.equals(raw.right_skip)
    raw['step']=raw.stage.map({f'E{x}.5':x-10 for x in range(10,17)})
    raw=raw.dropna(subset=['step']).copy()
    for side in ['left','right']:
        den=raw[side+'_inc']+raw[side+'_skip']
        raw[side]=(100*raw[side+'_inc']/den).where(den>=20)
    raw['canonical']=raw[['left','right']].mean(axis=1,skipna=False)
    k=['event','tissue','step']
    stage=raw.groupby(k).canonical.agg(['mean','count']).reset_index().query('count==2')
    nxt=stage.copy();nxt.step-=1
    x=stage.merge(nxt,on=k,suffixes=('_a','_b'),validate='one_to_one')
    return x.assign(canonical=x.mean_b-x.mean_a)[k+['canonical']]
def run(mode='published'):
    a,b=[pd.read_table(R/(p+'trajectory_predictions.tsv.gz')) for p in ['','external_']]
    d=a.merge(b,on=key,validate='one_to_one',suffixes=('_e','_x')).query('step<6').copy()
    assert all(np.allclose(d[c+'_e'],d[c+'_x']) for c in ['local_pred','control_pred'])
    d=d.rename(columns={'observed_x':'target','observed_e':'rna','local_pred_e':'local','control_pred_e':'distant'})
    if mode!='published':
        d=d.merge(matched_denominators(),on=['event','tissue','step'],validate='many_to_one')
        if mode=='canonical':d['target']=d.canonical
    d['zero']=0.
    for p in preds:d['error_'+p]=(d[p]-d.target).abs()
    totals=[]
    for label,v in [('daily',d),('ENCODE_robust_switch',d[d.strong_e]),('unflagged',d[~(d.flagged_e|d.flagged_x)])]:
        totals+=summarize(v,['tissue','step'],['error'],label)
    rows=[]
    for fid,v in d.groupby('fid'):
        by={t:h.set_index('step').sort_index() for t,h in v.groupby('tissue')}
        for pair in [(t,) for t in by]+list(combinations(sorted(by),2)):
            x=by[pair[0]][['target',*preds]]
            if len(pair)==2:x=x.subtract(by[pair[1]][x.columns],axis=0).dropna()
            if len(x)<4:continue
            record=dict(gene=v.gene.iat[0],event=v.event.iat[0],fid=fid,tissues=' / '.join(pair),n=len(x),kind='within' if len(pair)==1 else 'between')
            for p in preds:record.update({k+'_'+p:val for k,val in calc(x.target.to_numpy(),x[p].to_numpy()).items()})
            rows.append(record)
    z=pd.DataFrame(rows)
    for k,v in z.groupby('kind'):totals+=summarize(v,['tissues'],['error','shape','peak'],k)
    out=pd.DataFrame(totals)
    for name,obj in [('summary',out),('profiles',z),('intervals',d[key+['target',*preds,'strong_e','strong_x','flagged_x','flagged_e']])]:
        obj.to_csv(R/('trajectory_rna_benchmark_'+('' if mode=='published' else mode+'_')+name+'.tsv.gz'),sep='\t',index=False)
    print(out[out.source.isin(preds)].pivot(index=['group','genes','rows','metric'],columns='source',values='mean').round(3))
    print(out.query("group=='between' and metric=='shape'").round(3))
if __name__=='__main__':
    for mode in ['published','canonical','common']:run(mode)
