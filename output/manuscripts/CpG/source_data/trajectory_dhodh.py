"""Trace the orthologue of the published DHODH exon through all eight mouse heart stages."""
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from trajectory_test import HERE,A,age,STAGES
def run():
    old=pd.read_table(HERE.parent/'dhodh_encode_exonic_cpgs.tsv').query("tissue=='heart'").rename(columns={'mm10_C':'pos0'})
    sources=pd.read_table(A/'wgbs_manifest.tsv').query("tissue=='heart'").copy()
    sources['stage']=sources.stage.map(age);sources=sources[sources.stage.isin(STAGES)]
    rows=[]
    for r in sources.itertuples():
        f=A/'wgbs_dyads'/f'{r.file_accession}_{r.md5}.parquet'
        d=pq.read_table(f,filters=[('chrom','=','chr8'),('pos0','>=',109596029),('pos0','<',109596217)]).to_pandas()
        assert set(d.pos0)==set(old.pos0)
        rows.append(d.assign(pct=d.depth_times_pct/d.depth,biosample=r.biosample,stage=r.stage,accession=r.file_accession,flags=r.experiment_flags))
    z=pd.concat(rows);assert len(z)==96
    match=z.merge(old[['biosample','pos0','depth','pct']],on=['biosample','pos0'],suffixes=('','_old'),validate='one_to_one')
    assert np.allclose(match.depth,match.depth_old) and np.allclose(match.pct,match.pct_old,atol=.001)
    z.to_csv(HERE/'trajectory_dhodh_heart_methylation.tsv',sep='\t',index=False)
    m=z[z.depth>=5].groupby(['pos0','stage']).pct.agg(['mean','count'])
    print(m['mean'].where(m['count']==2).unstack().reindex(columns=STAGES).round(1))
    rna=pd.read_table(HERE.parent/'dhodh_encode_heart_junctions.tsv');rna['stage']=rna.stage.map(age)
    rna.to_csv(HERE/'trajectory_dhodh_heart_rna.tsv',sep='\t',index=False)
    print(rna.groupby('assay')[['left_inclusion','right_inclusion','skipping']].sum())
if __name__=='__main__':run()
