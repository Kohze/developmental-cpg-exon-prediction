"""Compare the nominated Tcf12 site with callable neighbors in the same methylomes."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A,age,STAGES

SITE=72156447
def extract():
    manifest=pd.read_table(A/'wgbs_manifest.tsv')
    v=manifest[manifest.tissue.isin(['hindbrain','midbrain']) | ((manifest.tissue=='forebrain') & manifest.stage.isin(['embryonic 10.5 days','embryonic 11.5 days']))]
    def load(s):
        pf=pq.ParquetFile(A/'wgbs_dyads'/f'{s.file_accession}_{s.md5}.parquet')
        rows=[]
        for i in range(pf.num_row_groups):
            rg=pf.metadata.row_group(i)
            ch,x=(rg.column(j).statistics for j in (0,1))
            if not (ch.min<='chr9'<=ch.max and x.min<=SITE+10000 and x.max>=SITE-10000):continue
            d=pf.read_row_group(i).to_pandas()
            d=d[(d.chrom=='chr9') & d.pos0.between(SITE-10000,SITE+10000) & (d.depth>=5)].copy()
            d['meth']=d.depth_times_pct/d.depth
            rows.append(d[['pos0','depth','meth']])
        return pd.concat(rows).assign(tissue=s.tissue,stage=age(s.stage),biosample=s.biosample,accession=s.file_accession)
    with ThreadPoolExecutor(4) as pool:d=pd.concat(pool.map(load,v.itertuples()))
    assert not d.duplicated(['biosample','pos0']).any()
    d.to_csv(HERE/'trajectory_tcf12_region_calls.tsv.gz',sep='\t',index=False)
    return d

def score(d):
    truth=pd.read_table(HERE/'trajectory_excursions_tcf12_rna_dna.tsv')
    comp=truth[truth.assay=='Local CpG'].merge(d[d.pos0==SITE],on=['tissue','stage','biosample'],validate='one_to_one')
    assert len(comp)==32 and np.max(abs(comp.value-comp.meth))<.001
    full=d.groupby('pos0').biosample.nunique().eq(36)
    d=d[d.pos0.isin(full[full].index)]
    g=d.groupby(['pos0','tissue','stage']).meth
    m=g.mean().unstack(['tissue','stage'])
    den=m['forebrain','E10.5']-m['forebrain','E11.5']
    separation=g.min().unstack(['tissue','stage'])['forebrain','E10.5']-g.max().unstack(['tissue','stage'])['forebrain','E11.5']
    r=pd.read_table(A/'daily_one_discovery_per_event.tsv')
    tx=r[(r.gene=='Tcf12') & r.event.str.contains('71868998')].iloc[0]
    gain=(tx.left_delta+tx.right_delta)/2
    print('full',len(m),'matched',((den>=15)&(separation>=5)).sum())
    from itertools import product
    specimen_rows=[]
    for tissue,stage in [('midbrain','E14.5'),('hindbrain','E13.5')]:
        v=d[d.tissue==tissue]
        tabs=[v[v.stage==k].pivot(index='pos0',columns='biosample',values='meth') for k in ['E10.5',stage,'P0']]
        for a,b,c in product(*(tab.columns for tab in tabs)):
            value=pd.concat([tabs[0][a],tabs[2][c]],axis=1).min(axis=1)-tabs[1][b]
            specimen_rows.append(dict(tissue=tissue,early=a,intermediate=b,birth=c,rank=int(1+(value>value[SITE]).sum()),dip=value[SITE]))
    pd.DataFrame(specimen_rows).to_csv(HERE/'trajectory_tcf12_region_specimen_ranks.tsv',sep='\t',index=False)
    records=[]
    for t,idx in [('hindbrain',3),('midbrain',4)]:
        ref=truth[(truth.tissue==t)&(truth.assay=='External RNA')].groupby('stage').value.mean().reindex(STAGES).to_numpy()
        mat=m[t][STAGES].to_numpy()
        for j,pos in enumerate(m.index):
            if den[pos]<15 or separation[pos]<5:continue
            pred=np.clip(-gain*np.diff(mat[j])/den[pos],-100,100)
            path=np.r_[0,np.cumsum(pred)]
            delta=path[idx]-max(path[0],path[-1])
            obs=ref[idx]-max(ref[0],ref[-1])
            records.append(dict(pos0=pos,tissue=t,offset=pos-SITE,training_loss=den[pos],gap=separation[pos],daily_mae=abs(pred-np.diff(ref)).mean(),excursion=delta,target=obs,excursion_error=abs(delta-obs),minimum=STAGES[mat[j].argmin()]))
    z=pd.DataFrame(records)
    z.to_csv(HERE/'trajectory_tcf12_region_scores.tsv',sep='\t',index=False)
    print(z[z.pos0==SITE].to_string(index=False))
    for label,q in [('hindbrain',z[z.tissue=='hindbrain']),('midbrain',z[z.tissue=='midbrain']),('pooled',z.groupby('pos0',as_index=False)[['daily_mae','excursion_error']].mean())]:
        for c in ['daily_mae','excursion_error']:
            v=q.set_index('pos0')[c];print(label,c,'rank',1+(v<v[SITE]).sum(),'of',len(v),'nominated',round(v[SITE],2),'median',round(v.median(),2),'best',v.idxmin())
    return z
if __name__=='__main__':score(extract())
