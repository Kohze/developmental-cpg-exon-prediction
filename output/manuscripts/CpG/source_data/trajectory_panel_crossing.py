"""Freeze tissue-pair timing comparisons in ENCODE and apply the same levels to external RNA."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from trajectory_test import A,age

R=Path(__file__).resolve().parent
STAGES=[f'E{n}.5' for n in range(11,17)]

def profiles():
    x=pd.read_table(R/'external_all_stage_counts.tsv.gz')
    ext=x.rename(columns={'left_inc':'left_inclusion','right_inc':'right_inclusion','sample_acc':'biosample','left_skip':'skipping'})
    assert ext.skipping.eq(ext.right_skip).all()
    meta=pd.read_table(A/'rna_manifest.tsv').query("assay=='polyA plus RNA-seq'")[['biosample','stage','tissue']].drop_duplicates()
    meta.stage=meta.stage.map(age)
    events=x[['event','gene']].drop_duplicates()
    q=pd.concat([pd.read_table(A/name) for name in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
    enc=q.merge(events,on='event',validate='many_to_one').merge(meta,on='biosample',validate='many_to_one')
    rows=[]
    for label,v in [('ENCODE',enc),('external',ext)]:
        v=v[v.stage.isin(STAGES)&v.tissue.isin(x.tissue.unique())].copy()
        assert not v.duplicated(['event','biosample']).any()
        for key in ['left','right']:
            den=v[key+'_inclusion']+v.skipping
            v[key]=(100*v[key+'_inclusion']/den).where(den>=20)
        v['usage']=v[['left','right']].mean(axis=1,skipna=False)
        z=v.groupby(['gene','event','tissue','stage']).usage.agg(['mean','count']).query('count==2').reset_index()
        rows.append(z.assign(study=label))
    return pd.concat(rows,ignore_index=True)

def day(v,target,sign):
    y=v*sign;t=target*sign
    if y[0]>=t:return np.nan
    ix=np.flatnonzero((y[:-1]<t)&(y[1:]>=t))
    if not len(ix):return np.nan
    j=ix[0];return 11.5+j+(t-y[j])/(y[j+1]-y[j])

def run():
    data=profiles()
    data.to_csv(R/'trajectory_panel_crossing_means.tsv',sep='\t',index=False)
    m=data.pivot(index=['gene','event','tissue','study'],columns='stage',values='mean').reindex(columns=STAGES).dropna()
    rows=[]
    for (gene,event),group in m.groupby(level=['gene','event']):
        local=group.droplevel(['gene','event'])
        tissues=sorted(t for t in local.index.get_level_values('tissue').unique() if (t,'ENCODE') in local.index and (t,'external') in local.index)
        for t1,t2 in combinations(tissues,2):
            tra=local.loc[[(t1,'ENCODE'),(t2,'ENCODE')]].to_numpy()
            net=tra[:,-1]-tra[:,0]
            if min(abs(net))<10 or np.prod(net)<=0:continue
            sign=np.sign(net[0])
            oriented=tra*sign
            lo=max(oriented[:,0]);hi=min(oriented[:,-1])
            target=sign*(lo+hi)/2 if hi>lo else np.nan
            rec=dict(gene=gene,event=event,tissue1=t1,tissue2=t2,direction=sign,overlap=hi-lo,target=target,net1=net[0],net2=net[1])
            for study in ['ENCODE','external']:
                v=local.loc[[(t1,study),(t2,study)]].to_numpy()
                rec[study+'_min_signed_net']=min(sign*(v[:,-1]-v[:,0]))
                for rule,ts in [('common',[target]*2),('fixed50',[50]*2),('half',(v[:,0]+v[:,-1])/2)]:
                    times=[day(a,b,sign) for a,b in zip(v,ts)]
                    rec[study+'_'+rule]=times[1]-times[0]
            rows.append(rec)
    out=pd.DataFrame(rows)
    out.to_csv(R/'trajectory_panel_crossing_pairs.tsv',sep='\t',index=False)
    print('all',len(out),out.event.nunique(),out.gene.nunique())
    for minimum in [0,.25,.5]:
        q=out.dropna(subset=['ENCODE_half','ENCODE_common'])
        q=q[(q.ENCODE_half.abs()>minimum)&(q.ENCODE_common.abs()>minimum)].copy()
        q['reversed']=q.ENCODE_half*q.ENCODE_common<0
        print('min',minimum,'ENCODE',len(q),q.reversed.sum())
        for rev,h in q.groupby('reversed'):
            h=h.dropna(subset=['external_half','external_common'])
            print(rev,len(h),((h.ENCODE_half*h.external_half>0)&(h.ENCODE_common*h.external_common>0)).sum(),h.gene.nunique())
if __name__=='__main__':run()
