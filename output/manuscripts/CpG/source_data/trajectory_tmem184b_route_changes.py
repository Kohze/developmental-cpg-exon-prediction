"""Resolve Tmem184b cassette routes in both RNA annotations and quantify each RNA pool."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parent
EVENT='ENSMUSG00000009035.15:79362885-79363657-79363678-79365284'
def run(root):
    external_annotation=root/'trajectory_tmem184b_external_annotation.tsv'
    if not external_annotation.exists():
        sys.path.insert(0,str(root.parent))
        from granule_transcript_routes import annotation
        e=pd.read_table(root/'external_all_stage_counts.tsv.gz')
        annotation(e[e.event.eq(EVENT)].drop_duplicates('event')).to_csv(external_annotation,sep='\t',index=False)
    ext=pd.read_table(external_annotation)
    ext['route']=np.select([ext.include,ext.skip],['inclusion','skipping'],default='other')
    feats=pd.read_table(root/'trajectory_tmem184b_gene_features.tsv').query("gene=='Tmem184b' and feature=='exon'")
    route={}
    for tx,g in feats.groupby('tx'):
        ex=sorted(zip(g.start,g.end))
        links={(a[1],b[0]) for a,b in zip(ex,ex[1:])}
        route[tx]='inclusion' if {(79362885,79363657),(79363678,79365284)}<=links else 'skipping' if (79362885,79365284) in links else 'other'
    en=pd.read_table(root/'trajectory_tmem184b_neighbor_expression.tsv.gz').query("gene=='Tmem184b'").copy()
    en['route']=en.transcript_id.map(route)
    ex=pd.read_table(root/'trajectory_exchange_external_tpm.tsv').query("gene=='ENSMUSG00000009035'").rename(columns={'tpm':'TPM','gsm':'file'})
    ex['route']=ex.transcript.map(ext.set_index('transcript').route)
    data=pd.concat([en.assign(series='ENCODE'),ex.assign(series='GSE100685')])
    data=data[data.tissue.isin(['hindbrain','midbrain','forebrain'])]
    assert data.route.notna().all()
    groups=data.groupby(['series','tissue','stage','file','route']).TPM.sum().unstack()
    groups['total']=groups.sum(axis=1)
    groups['fraction']=100*groups.inclusion/(groups.inclusion+groups.skipping)
    groups.to_csv(root/'trajectory_tmem184b_route_specimens.tsv',sep='\t')
    rows=[]
    for (s,t),g in groups.groupby(level=['series','tissue']):
        day=14 if t=='forebrain' else 13
        early=g.xs(f'E{day-1}.5',level='stage')
        late=g.xs(f'E{day}.5',level='stage')
        for metric in groups.columns:
            a,b=early[metric],late[metric]
            assert len(a)==len(b)==2
            rows.append(dict(series=s,tissue=t,metric=metric,early=a.mean(),late=b.mean(),change=b.mean()-a.mean(),smallest=b.min()-a.max(),largest=b.max()-a.min()))
    out=pd.DataFrame(rows)
    out.to_csv(root/'trajectory_tmem184b_route_changes.tsv',sep='\t',index=False)
    pools=out[out.metric.isin(['inclusion','skipping'])].copy()
    pools['log_change']=np.log(pools.late/pools.early)
    ratio=pools.pivot(index=['series','tissue'],columns='metric',values='log_change')
    ratio['log_ratio_change']=ratio.inclusion-ratio.skipping
    ratio['skipping_share']=(-ratio.skipping/ratio.log_ratio_change)
    ratio.to_csv(root/'trajectory_tmem184b_route_logratio.tsv',sep='\t')
    print(out.pivot(index=['series','tissue'],columns='metric',values='change').round(2))
if __name__=='__main__':run(ROOT)
