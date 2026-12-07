"""Require two RNA studies to agree on the signed switch day in each tissue before scoring DNA."""
from itertools import combinations
import numpy as np
import pandas as pd
from trajectory_rna_benchmark import R
def unique_peak(x):
    ids=np.flatnonzero(np.isclose(abs(x),abs(x).max()))
    return (x.index[ids[0]],int(np.sign(x.iloc[ids[0]]))) if len(ids)==1 and x.iloc[ids[0]]!=0 else (-1,0)
def run():
    d=pd.read_table(R/'trajectory_rna_benchmark_canonical_intervals.tsv.gz')
    rows=[]
    for fid,v in d.groupby('fid'):
        by={t:h.set_index('step').sort_index() for t,h in v.groupby('tissue')}
        for l,r in combinations(sorted(by),2):
            dates=by[l].index.intersection(by[r].index)
            if len(dates)<3:continue
            profiles=[g.loc[dates] for g in [by[l],by[r]]]
            peaks={p:[unique_peak(g[p]) for g in profiles] for p in ['rna','target','local','distant']}
            a,b=peaks['rna']
            if a[0]==b[0] or a[1]!=b[1] or a[1]==0:continue
            row=dict(gene=v.gene.iat[0],fid=fid,event=v.event.iat[0],tissue1=l,tissue2=r,days=','.join(map(str,dates)),step1=a[0],step2=b[0],direction=a[1],rna_replicated=peaks['rna']==peaks['target'])
            for p in ['local','distant']:row[p+'_match']=peaks[p]==peaks['rna']
            row['minimum_RNA_change']=min(abs(g.loc[k[0],p]) for g,k in zip(profiles,[a,b]) for p in ['rna','target'])
            row['flagged']=any((g.flagged_e|g.flagged_x).any() for g in profiles)
            rows.append(row)
    z=pd.DataFrame(rows);z.to_csv(R/'trajectory_rna_benchmark_signed_switches.tsv',sep='\t',index=False)
    for label,v in [('all',z),('replicated',z[z.rna_replicated]),('replicated10',z[z.rna_replicated&(z.minimum_RNA_change>=10)])]:
        print(label,len(v),len(v.drop_duplicates(['event','tissue1','tissue2','days','step1','step2'])),v.gene.nunique(),v.local_match.sum(),v.distant_match.sum())
        if label!='all':print(v[v.local_match|v.distant_match].to_string(index=False))
if __name__=='__main__':run()
