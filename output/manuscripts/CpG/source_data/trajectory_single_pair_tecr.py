"""Quantify the trade-off between the three Tecr tissue signs over every two-site mixing weight."""
from itertools import combinations
import numpy as np
import pandas as pd
from trajectory_single_pair_fit import ROOT,paired,combine

def main():
    en=pd.read_table(ROOT/'trajectory_predictions.tsv.gz').query("gene=='Tecr'")
    ex=pd.read_table(ROOT/'external_trajectory_predictions.tsv.gz')
    t=paired(en[~en.tissue.isin(ex.tissue.unique())],1253,1254)
    d=paired(ex[ex.gene=='Tecr'],1253,1254)
    both=d[d.step.isin([1,2])].groupby('tissue')
    assert (both.size()==2).all() and set(both.groups)=={'forebrain','hindbrain','liver'}
    v=both[['observed_a','local_pred_a','local_pred_b']].sum()
    orient=np.sign(v.observed_a);intercept=orient*v.local_pred_b;slope=orient*(v.local_pred_a-v.local_pred_b)
    roots=(-intercept/slope);lower=max([0,*roots[slope>0]]);upper=min([1,*roots[slope<0]])
    options={0.,1.}
    for i,j in combinations(v.index,2):
        if slope[i]!=slope[j]:
            crossing=(intercept[j]-intercept[i])/(slope[i]-slope[j])
            if 0<=crossing<=1:options.add(crossing)
    optimal=max(options,key=lambda b:(intercept+b*slope).min())
    rows=[]
    for omit in ['none',*sorted(t.tissue.unique())]:
        train=t[t.tissue!=omit]
        w,_,_=combine(train,d.copy(),'local_pred')
        for tissue in v.index:
            rows.append(dict(omitted=omit,downstream_weight=w,tissue=tissue,prediction=v.at[tissue,'local_pred_b']+w*(v.at[tissue,'local_pred_a']-v.at[tissue,'local_pred_b']),observed=v.at[tissue,'observed_a'],sign_lower=lower,sign_upper=upper,oracle_weight=optimal,oracle_weakest=(intercept+optimal*slope).min()))
    z=pd.DataFrame(rows)
    z.to_csv(ROOT/'trajectory_single_pair_tecr.tsv',sep='\t',index=False)
    print(z[z.omitted=='none'].round(5));print(z.groupby('omitted').downstream_weight.first().round(4))
if __name__=='__main__':main()
