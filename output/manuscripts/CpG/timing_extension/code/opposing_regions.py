"""Screen matched three-region RNA intervals for replicated changes in opposing directions."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parents[1]/'source_data'
SRC=OUT.parents[1]/'source_data'
RAW=OUT.parents[4]/'analysis/tissue_switches/all_switches_dec01'
BRAIN=['forebrain','hindbrain','midbrain']
AGES=[f'E{d}.5' for d in range(10,17)]+['P0']
KEY=['gene','event','tissue','step']

def source():
    pairs=pd.read_table(SRC/'cpg_discovery_depth_matched_pairs.tsv')[['gene','event','assay']].drop_duplicates()
    a=pd.concat([pd.read_table(RAW/(s+'junction_specimens.tsv.gz')) for s in ['cassette_','additional_complete_']])
    meta=pd.read_table(RAW/'rna_manifest.tsv')[['biosample','assay','tissue','stage']]
    a=a.merge(meta,on='biosample',validate='many_to_one').merge(pairs,on=['event','assay'],validate='many_to_one')
    a['stage']=a.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
    b=pd.read_table(SRC/'external_all_stage_counts.tsv.gz').rename(columns={'sample_acc':'biosample'})
    for edge in ['left','right']:
        a[edge+'_inc']=a[edge+'_inclusion']
        a[edge+'_total']=a[edge+'_inc']+a.skipping
    c=pd.concat([a.assign(series='ENCODE'),b.assign(series='GSE100685')],ignore_index=True)
    c=c[c.tissue.isin(BRAIN)&c.stage.isin(AGES)&c[['left_total','right_total']].min(axis=1).ge(20)].copy()
    c['step']=c.stage.map(dict(zip(AGES,range(8))))
    fields=['left_inc','left_total','right_inc','right_total']
    c=c[c.groupby(KEY+['series']).biosample.transform('nunique')==2]
    c=c[KEY+['series','biosample']+fields].drop_duplicates()
    assert not c.duplicated(KEY+['series','biosample']).any()
    c.to_csv(OUT/'brain_region_specimens.tsv.gz',sep='\t',index=False)

def main():
    c=pd.read_table(OUT/'brain_region_specimens.tsv.gz')
    for edge in ['left','right']:
        c[edge]=100*c[edge+'_inc']/c[edge+'_total']
    c['avg']=(c.left+c.right)/2
    agg=c.groupby(KEY+['series'])[['left','right','avg']].agg(['min','max','mean'])
    agg.columns=['_'.join(k) for k in agg.columns]
    a=agg.reset_index()
    z=a.merge(a.assign(step=a.step-1),on=KEY+['series'],suffixes=('0','1'),validate='one_to_one')
    records=[]
    components=[]
    for (gene,event,step),g in z.groupby(['gene','event','step']):
        if len(g)!=6:continue
        g=g.set_index(['series','tissue'])
        changes=(g.avg_mean1-g.avg_mean0).unstack(level='series')
        x,y=changes.ENCODE,changes.GSE100685
        components.append([gene,event,step,x.mean()*y.mean(),(x*y).mean()])
        for r1,r2 in combinations(BRAIN,2):
            row=[gene,event,step,r1,r2]
            for series in ['ENCODE','GSE100685']:
                for region in [r1,r2]:
                    s=g.loc[series,region]
                    delta=s.avg_mean1-s.avg_mean0
                    signed_gap=(min(s.left_min1-s.left_max0,s.right_min1-s.right_max0) if delta>0 else
                                min(s.left_min0-s.left_max1,s.right_min0-s.right_max1))
                    row.extend([delta,signed_gap])
            records.append(row)
    result=pd.DataFrame(records,columns='gene event step region1 region2 enc1 gap_e1 enc2 gap_e2 ext1 gap_x1 ext2 gap_x2'.split())
    for order,fields in [('enc',['enc1','enc2','gap_e1','gap_e2']),('ext',['ext1','ext2','gap_x1','gap_x2'])]:
        r,s,g,h=[result[k] for k in fields]
        result[order+'_opposes']=(r*s<0)&(np.minimum(abs(r),abs(s))>=5)&(np.minimum(g,h)>0)
    result['replicates']=result.enc_opposes&result.ext_opposes&(result.enc1*result.ext1>0)
    result.to_csv(OUT/'opposing_region_tests.tsv',sep='\t',index=False)
    parts=pd.DataFrame(components,columns=['gene','event','step','shared','total'])
    coverage=[]
    for window,sub in [('all',parts),('embryonic',parts[parts.step<6])]:
        genes=sub.groupby(['gene','event'])[['shared','total']].mean().groupby(level='gene').mean()
        ix=np.random.default_rng(20261208).integers(len(genes),size=(5000,len(genes)))
        bs=genes.to_numpy()[ix].mean(axis=1)
        coverage.append([window,len(genes),len(sub),genes.shared.mean()/genes.total.mean(),
                         *np.quantile(bs[:,0]/bs[:,1],[.025,.975])])
    pd.DataFrame(coverage,columns='calendar genes exon_intervals shared_fraction low high'.split()).to_csv(OUT/'rna_coverage.tsv',sep='\t',index=False)
if __name__=='__main__':
    import sys
    if '--extract' in sys.argv:source()
    main()
