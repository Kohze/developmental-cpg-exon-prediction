"""Separate brain-region mean and differences, and audit shared endpoints in temporal reversals."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parents[1]/'source_data'
SRC=OUT.parents[1]/'source_data'
FEATURE=['gene','event','discovery','fid','step']
BRAIN=['forebrain','hindbrain','midbrain']

def balanced(data,keys):
    a=data.groupby(keys).mean(numeric_only=True)
    for n in range(len(keys)-1,0,-1):
        a=a.groupby(level=keys[:n]).mean()
    return a

def summarize(d,panel,version):
    rows=[]
    for key,sub in d.groupby(FEATURE):
        if set(sub.tissue)!=set(panel):continue
        x,y,c,n=sub[['enc','ext','local','distant']].to_numpy().T
        row=dict(zip(FEATURE,key))
        for label,pred in [('rna',x),('local',c),('distant',n)]:
            row[label+'_common']=pred.mean()*y.mean()
            row[label+'_regional']=np.mean((pred-pred.mean())*(y-y.mean()))
            row[label+'_total']=np.mean(pred*y)
            assert np.isclose(row[label+'_total'],row[label+'_common']+row[label+'_regional'])
        for label,v in [('enc',x),('ext',y),('local',c),('distant',n)]:
            row[label+'_common_sq']=v.mean()**2
            row[label+'_regional_sq']=np.var(v)
        rows.append(row)
    if not rows:return []
    records=pd.DataFrame(rows)
    g=balanced(records.drop(columns='discovery'),['gene','event','fid','step'])
    results=[]
    def value(m,label,mode):
        if mode=='common_fraction':
            return m[label+'_common']/m[label+'_total']
        predicted='enc' if label=='rna' else label
        return m[label+'_'+mode]/np.sqrt(m[predicted+'_'+mode+'_sq']*m['ext_'+mode+'_sq'])
    rng=np.random.default_rng(20261208)
    idx=rng.integers(len(g),size=(3000,len(g)))
    boot=pd.DataFrame(g.to_numpy()[idx].mean(axis=1),columns=g.columns)
    for label in ['rna','local','distant','local_minus_distant']:
        for mode in ['common','regional']+(['common_fraction'] if label=='rna' else []):
            def statistic(m):
                if label=='local_minus_distant':
                    return value(m,'local',mode)-value(m,'distant',mode)
                return value(m,label,mode)
            estimate=statistic(g.mean())
            lo,hi=np.nanquantile(statistic(boot),[.025,.975])
            loo=[statistic((g.sum()-row)/(len(g)-1)) for _,row in g.iterrows()]
            results.append([version,' / '.join(panel),len(g),len(records),len(records[['event','step']].drop_duplicates()),label,mode,estimate,lo,hi,min(loo),max(loo)])
    return results

def main():
    keys=FEATURE+['tissue']
    a=pd.read_table(SRC/'trajectory_predictions.tsv.gz');b=pd.read_table(SRC/'external_trajectory_predictions.tsv.gz')
    d=a.merge(b,on=keys,validate='one_to_one',suffixes=('_a','_b'))
    assert np.allclose(d.local_pred_a,d.local_pred_b) and np.allclose(d.control_pred_a,d.control_pred_b)
    d=d.rename(columns={'observed_a':'enc','observed_b':'ext','local_pred_a':'local','control_pred_a':'distant'})
    results=[]
    dates=pd.read_table(SRC/'cpg_discovery_depth_matched_pairs.tsv')[['fid','first','last']]
    d=d.merge(dates,on='fid',validate='many_to_one')
    for panel in [BRAIN,*combinations([*BRAIN,'liver'],2)]:
        z=d[d.tissue.isin(panel)].copy()
        complete=z.groupby(FEATURE).tissue.transform('nunique')==len(panel)
        z=z[complete]
        results+=summarize(z,panel,'raw')
        results+=summarize(z[z.step<6],panel,'embryonic')
        results+=summarize(z[z['first']!=10.5+z.step],panel,'other calibration date')
        # Within each panel, remove sustained region-specific drift before comparing fluctuations.
        group=['gene','event','fid','discovery','tissue']
        repeat=z.groupby(group).step.transform('nunique')>=2
        q=z.loc[repeat].copy()
        for col in ['enc','ext','local','distant']:
            q[col]-=q.groupby(group)[col].transform('mean')
        results+=summarize(q,panel,'centered across intervals')
    pd.DataFrame(results,columns='version regions genes feature_intervals exon_intervals source metric estimate low high omit_min omit_max'.split()).to_csv(OUT/'regional_geometry.tsv',sep='\t',index=False)

if __name__=='__main__':main()
