"""Fit the brain-wide and region-specific developmental targets separately."""
import numpy as np
import pandas as pd
from itertools import combinations
from regional_components import OUT,SRC,FEATURE,BRAIN,summarize
from calibration_audit import rolling_coefficients, gene_mean

def main():
    a,b=[pd.read_table(SRC/f) for f in ['trajectory_predictions.tsv.gz','external_trajectory_predictions.tsv.gz']]
    u=a.merge(b,on=FEATURE+['tissue'],suffixes=('_a','_b'),validate='one_to_one').rename(columns={
        'observed_a':'enc','observed_b':'ext','local_pred_a':'local','control_pred_a':'distant'})
    matched=[]
    for pair in combinations(BRAIN,2):
        support=u[u.tissue.isin([*pair,'liver'])]
        support=support[support.groupby(FEATURE).tissue.transform('nunique')==3]
        for panel in [pair,(pair[0],'liver'),(pair[1],'liver')]:
            matched.extend(summarize(support[support.tissue.isin(panel)],panel,' + '.join([*pair,'liver'])))
    pd.DataFrame(matched,columns='matching_panel regions genes feature_intervals exon_intervals source metric estimate low high omit_min omit_max'.split()).to_csv(OUT/'matched_liver.tsv',sep='\t',index=False)
    k=['gene','event','tissue','step']
    enc=pd.read_table(OUT/'brain_region_specimens.tsv.gz').query('series=="ENCODE"').copy()
    enc['level']=50*(enc.left_inc/enc.left_total+enc.right_inc/enc.right_total)
    levels=enc.groupby(k,as_index=False)['level'].mean()
    prev=levels.assign(step=levels.step+1).merge(levels,on=k,suffixes=('0','1'))
    prev['prior']=prev.level1-prev.level0
    z=u[u.tissue.isin(BRAIN)].merge(prev[k+['prior']],on=k,validate='many_to_one')
    z=z[z.groupby(FEATURE).tissue.transform('nunique')==3].copy()
    dates=pd.read_table(SRC/'cpg_discovery_depth_matched_pairs.tsv')[['fid','first']]
    z=z.merge(dates,on='fid',validate='many_to_one')
    vals=['prior','enc','ext','local','distant']
    common=z.groupby(FEATURE)[vals+['first']].mean().reset_index().assign(pair='brain mean')
    residual=z.copy()
    residual[vals]=z[vals]-z.groupby(FEATURE)[vals].transform('mean')
    residual['pair']=residual.tissue
    summaries=[]
    for label,table in [('brain mean',common),('regional residual',residual)]:
        for scope,t in [('all',table),('off calibration',table[table['first']!=10.5+table.step])]:
            t=t.copy();t['observed_enc']=t.enc;genes=sorted(t.gene.unique())
            for den in [20,100]:
                for feature in ['local','distant']:
                    t['local_pred_enc']=t[feature]
                    base=rolling_coefficients(t,genes,den,False)
                    model=rolling_coefficients(t,genes,den,True)
                    r=t[['gene','event','pair','step']].copy()
                    r['baseline']=abs(t.ext-t.prior*t.gene.map(base.rna))
                    r['combined']=abs(t.ext-t.prior*t.gene.map(model.rna)-t[feature]*t.gene.map(model.local))
                    by=gene_mean(r);effects=by.combined-by.baseline
                    lo,hi=np.quantile(np.random.default_rng(20261208).choice(effects,(5000,len(effects))).mean(1),[.025,.975])
                    summaries.append([label,scope,1/den,feature,len(genes),len(t[FEATURE].drop_duplicates()),by.baseline.mean(),by.combined.mean(),effects.mean(),lo,hi])
    pd.DataFrame(summaries,columns='target scope grid feature genes feature_intervals baseline combined delta low high'.split()).to_csv(OUT/'component_forecasts.tsv',sep='\t',index=False)

if __name__=='__main__':main()
