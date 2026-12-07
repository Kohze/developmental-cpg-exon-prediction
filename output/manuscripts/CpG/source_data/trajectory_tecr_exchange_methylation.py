"""Compare the two nominated sites during the observed neural leader-exchange intervals."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
inputs=root if (root/'daily_frozen_cpg_specimens.tsv.gz').is_file() else root.parent/'all_switches_dec01'

def methylomes():
    early=pd.read_table(inputs/'daily_frozen_cpg_specimens.tsv.gz')
    early['stage']='E'+early.age.astype(str)
    later=pd.read_table(root/'later_methylation.tsv.gz')
    later['stage']=later.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True)
    return pd.concat([early,later])

if __name__=='__main__':
    data=methylomes()
    rows=[]
    for fid,site in [(1253,'downstream'),(1254,'upstream')]:
        for new_leader,start,end in [('hindbrain','E11.5','E12.5'),('forebrain','E13.5','E14.5')]:
            for tissue in ['forebrain','hindbrain']:
                sub=data[(data.fid==fid)&(data.tissue==tissue)&data.stage.isin([start,end])].copy()
                sub['protected']=sub['mean'] if fid==1253 else 100-sub['mean']
                assert sub.biosample.is_unique
                a=sub.loc[sub.stage==start,'protected']; b=sub.loc[sub.stage==end,'protected']
                if len(a)==2 and len(b)==2:
                    diffs=[late-early for late in b for early in a]
                    rows.append(dict(site=site,exchange_tissue=new_leader,tissue=tissue,start=start,end=end,mean_change=b.mean()-a.mean(),range_min=min(diffs),range_max=max(diffs)))
    frame=pd.DataFrame(rows)
    frame.to_csv(root/'trajectory_tecr_exchange_methylation.tsv',sep='\t',index=False)
    print(frame.round(1).to_string(index=False))
    pairs=pd.read_table(inputs/'cpg_discovery_depth_matched_pairs.tsv')
    single=pairs.query("feature=='single'")
    meta=pd.concat([single[['fid','chrom','positions','signs']],single[['fid_other','chrom_other','positions_other','signs_other']].set_axis(['fid','chrom','positions','signs'],axis=1)]).drop_duplicates()
    assert meta.fid.is_unique
    meta['signs']=meta.signs.astype(int)
    prenatal=[f'E{d}.5' for d in range(10,17)]
    m=data[data.stage.isin(prenatal)&data.tissue.isin(['hindbrain','forebrain'])].merge(meta,on='fid',validate='many_to_one')
    m['protected']=m['mean'].where(m.signs.eq(1),100-m['mean'])
    st=m.groupby(['fid','tissue','stage']).protected.agg(['mean','count'])
    v=st['mean'].where(st['count']==2).unstack('stage').reindex(columns=prenatal).dropna()
    v=v.diff(axis=1).iloc[:,1:]
    rows=[]
    for fid,frame in v.groupby(level='fid'):
        f=frame.droplevel('fid')
        if len(f)!=2:continue
        scores=[f.loc[t].min() for t in ['hindbrain','forebrain']]
        aligned=all(f.loc[t,stage]==score and score<0 for t,stage,score in zip(['hindbrain','forebrain'],['E12.5','E14.5'],scores))
        rows.append(dict(fid=fid,aligned=aligned,hindbrain_min=scores[0],forebrain_min=scores[1]))
    background=pd.DataFrame(rows).merge(meta,on='fid')
    # Different nominations of the same coordinate measure the same genomic site.
    unique=background.groupby(['chrom','positions']).agg(aligned=('aligned','any'),disagree=('aligned','nunique')).reset_index()
    assert unique.disagree.max()==1
    background.to_csv(root/'trajectory_tecr_exchange_background.tsv',sep='\t',index=False)
    print('background',len(unique),int(unique.aligned.sum()))
    print(background[background.fid.isin([1254,*pairs.loc[pairs.fid==1254,'fid_other'].tolist()])])
