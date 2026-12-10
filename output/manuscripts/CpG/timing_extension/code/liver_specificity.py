"""How often do the candidate cassettes reproduce a perinatal fall and recovery?"""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import gzip
import numpy as np
import pandas as pd
import requests
from scipy.io import mmread
from opposing_regions import SRC,OUT,RAW
from herc4_sorted import BASE

def additional(study,panel):
    base=study[-2:]+'/'+study
    urls={k:f'{BASE}/junctions/{base}/sra.junctions.{study}.ALL.{k}.gz' for k in ['MM','RR','ID']}
    urls['MD']=f'{BASE}/metadata/{base}/sra.sra.{study}.MD.gz'
    def fetch(k):
        response=requests.get(urls[k],timeout=(20,150));response.raise_for_status()
        return k,response.content
    with ThreadPoolExecutor(4) as pool:blobs=dict(pool.map(fetch,urls))
    def table(k):return pd.read_table(BytesIO(blobs[k]),compression='gzip')
    rr=table('RR')
    runs=table('ID').merge(table('MD')[['rail_id','sample_acc','sample_title']],on='rail_id',validate='one_to_one')
    with gzip.GzipFile(fileobj=BytesIO(blobs['MM'])) as stream:mat=mmread(stream).tocsr()
    assert mat.shape==(len(rr),len(runs))
    if study=='SRP043589':
        stages=runs.sample_title.str.extract(r'Day (-?\d+) rep')[0].map({'-2':'fetal','1':'newborn','3':'recovery'})
    else:
        stages=runs.sample_title.str.extract(r'development-(.+)\.fq')[0].map({'E17.5':'fetal','D1':'newborn','D3':'recovery'})
    cols=np.flatnonzero(stages.notna())
    mat=mat[:,cols];runs=runs.iloc[cols].assign(stage=stages.iloc[cols],series=study)
    loc=rr.set_index(['chromosome','strand','start','end'])
    assert loc.index.is_unique
    index=pd.Series(np.arange(len(rr)),index=loc.index)
    start=index.groupby(level=[0,1,2],sort=False).indices
    end=index.groupby(level=[0,1,3],sort=False).indices
    rows=[]
    for r in panel.itertuples():
        pre=(r.chrom,r.strand)
        obs=runs[['sample_acc','stage','series']].copy()
        for side,edge,all_idx in [('left',(r.left_anchor+1,r.start),start.get((*pre,r.left_anchor+1),[])),
                                  ('right',(r.end+1,r.right_anchor),end.get((*pre,r.right_anchor),[]))]:
            i=index.get((*pre,*edge))
            obs[side+'_inc']=0 if i is None else mat[int(i)].toarray().ravel()
            obs[side+'_total']=mat[np.array(all_idx,dtype=int)].sum(axis=0).A1
        bypass=index.get((*pre,r.left_anchor+1,r.right_anchor))
        obs['bypass']=0 if bypass is None else mat[int(bypass)].toarray().ravel()
        rows.append(obs.assign(gene=r.gene,event=r.event))
    return pd.concat(rows)

def main():
    external=pd.read_table(SRC/'external_all_stage_counts.tsv.gz').query('tissue=="liver"')
    panel=external[['event','gene','chrom','strand','left_anchor','start','end','right_anchor']].drop_duplicates()
    assert panel.event.is_unique
    out=[additional(study,panel) for study in ['SRP200024','SRP043589']]
    fields=['event','gene','sample_acc','stage','series','left_inc','left_total','right_inc','right_total','bypass']
    raw=pd.concat([pd.read_table(RAW/(q+'junction_specimens.tsv.gz')) for q in ['cassette_','additional_complete_']])
    meta=pd.read_table(RAW/'rna_manifest.tsv').query('tissue=="liver"')[['biosample','assay','stage']]
    pairs=pd.read_table(SRC/'cpg_discovery_depth_matched_pairs.tsv')[['assay','event','gene']].drop_duplicates()
    a=raw.merge(meta,on='biosample').merge(pairs,on=['assay','event'],validate='many_to_one')
    a['sample_acc']=a.biosample
    a['bypass']=a.skipping
    a['stage']=a.stage.map({'embryonic 16.5 days':'fetal','postnatal 0 days':'newborn'})
    for side in ['left','right']:
        a[side+'_inc']=a[side+'_inclusion'];a[side+'_total']=a[side+'_inc']+a.skipping
    b=external.copy();b['stage']=b.stage.map({'E16.5':'fetal','P0':'newborn'})
    assert (b.left_skip==b.right_skip).all()
    b['bypass']=b.left_skip
    out.extend([a.dropna(subset='stage').assign(series='ENCODE'),b.dropna(subset='stage').assign(series='GSE100685')])
    df=pd.concat([x[fields] for x in out],ignore_index=True)
    assert not df.duplicated(['event','series','sample_acc']).any()
    df.to_csv(OUT/'perinatal_panel_counts.tsv.gz',sep='\t',index=False)
    summarize(df)
    canonical(df)

def canonical(df):
    standardized=df.copy()
    for side in ['left','right']:
        standardized[side+'_total']=standardized[side+'_inc']+standardized.bypass
    summarize(standardized,'perinatal_canonical_scores.tsv')

def summarize(df,filename='perinatal_panel_scores.tsv'):
    rows=[]
    depth=df[['left_total','right_total']].min(axis=1)
    df=df.copy()
    for k in ['left','right']:df[k]=100*df[k+'_inc']/df[k+'_total'].where(depth>=20)
    for (event,gene),group in df.groupby(['event','gene']):
        record={'event':event,'gene':gene}
        for study,n in [('ENCODE',2),('GSE100685',2),('SRP200024',1),('SRP043589',3)]:
            sub=group[group.series==study]
            avg=sub.groupby('stage')[['left','right']].mean()
            avg=avg.where(sub.groupby('stage')[['left','right']].count()==n)
            for name,end,first in [('fall','fetal','newborn'),('recovery','recovery','newborn')]:
                if name=='recovery' and study in ['ENCODE','GSE100685']:continue
                v=avg.loc[end]-avg.loc[first] if {end,first}<=set(avg.index) else pd.Series({'left':np.nan,'right':np.nan})
                record[study+'_'+name]=v.mean(skipna=False)
                record[study+'_'+name+'_weak_anchor']=v.min(skipna=False)
        rows.append(record)
    scores=pd.DataFrame(rows)
    legs=[k for k in scores if k.endswith(('fall','recovery'))]
    scores['weakest_leg']=scores[legs].min(axis=1,skipna=False)
    scores['weakest_anchor_leg']=scores[[k+'_weak_anchor' for k in legs]].min(axis=1,skipna=False)
    scores.to_csv(OUT/filename,sep='\t',index=False)
if __name__=='__main__':
    import sys
    if '--fetch' in sys.argv:main()
    else:
        counts=pd.read_table(OUT/'perinatal_panel_counts.tsv.gz')
        summarize(counts)
        canonical(counts)
