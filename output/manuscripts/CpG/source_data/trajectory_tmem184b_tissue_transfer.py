"""Transfer the frozen Maff-intronic CpG and Tmem184b junction threshold to other tissues."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE=Path(__file__).resolve().parent
SITE=79354783
STAGES=[f'E{day}.5' for day in range(10,17)]
BRAIN=['forebrain','midbrain','hindbrain']

def extract(archive):
    m=pd.read_table(archive/'wgbs_manifest.tsv')
    m=m[m.stage.str.fullmatch(r'embryonic 1[0-6]\.5 days')].copy()
    def read(row):
        v=pq.read_table(
            archive/'wgbs_dyads'/f'{row.file_accession}_{row.md5}.parquet',
            columns=['depth','depth_times_pct'],filters=[('chrom','=','chr15'),('pos0','=',SITE)]).to_pandas()
        assert len(v)<=1
        depth=int(v.depth.iloc[0]) if len(v) else 0
        return dict(tissue=row.tissue,stage='E'+row.stage.split()[1],biosample=row.biosample,
                    accession=row.file_accession,depth=depth,protection=v.depth_times_pct.iloc[0]/depth if depth else np.nan)
    with ThreadPoolExecutor(4) as pool:
        out=pd.DataFrame(pool.map(read,m.itertuples()))
    assert not out.biosample.duplicated().any()
    out.to_csv(HERE/'trajectory_tmem184b_tissue_dna.tsv',sep='\t',index=False)

def analyze(root):
    dna=pd.read_table(root/'trajectory_tmem184b_tissue_dna.tsv').query('depth>=5')
    d=pd.read_table(root/'trajectory_exchange_junction_specimens.tsv.gz')
    ev,=pd.read_table(root/'trajectory_exchange_matched_timing.tsv').query("gene=='Tmem184b'").event.unique()
    d=d[(d.event==ev)&(d.left_inc+d.skipping>=20)&(d.right_inc+d.skipping>=20)].copy()
    d['inclusion']=50*(d.left_inc/(d.skipping+d.left_inc)+d.right_inc/(d.skipping+d.right_inc))
    cutoff,=pd.read_table(root/'trajectory_exchange_tmem184b_threshold_specimens.tsv').cutoff.unique()
    keys=['tissue','stage']
    r=d.groupby(['series']+keys).inclusion.agg(['mean','size']).rename(columns={'mean':'rna','size':'rna_n'})
    m=dna.groupby(keys).protection.agg(['mean','size']).rename(columns={'mean':'dna','size':'dna_n'})
    matched=r.reset_index().merge(m.reset_index(),on=keys,validate='many_to_one')
    matched.to_csv(root/'trajectory_tmem184b_tissue_stages.tsv',sep='\t',index=False)
    rows=[]
    for (series,tissue),g in matched.groupby(['series','tissue']):
        t=g.set_index('stage').reindex(STAGES)
        for i in range(1,len(t)):
            a,b=t.iloc[i-1:i+1].itertuples()
            if not all(x>=2 for x in [a.dna_n,b.dna_n,a.rna_n,b.rna_n]):continue
            rows.append(dict(series=series,tissue=tissue,start=a.Index,end=b.Index,
                             dna_before=a.dna,dna_after=b.dna,rna_before=a.rna,rna_after=b.rna,
                             dna_change=b.dna-a.dna,rna_change=b.rna-a.rna,upcross=a.rna<=cutoff<b.rna))
    out=pd.DataFrame(rows)
    out.to_csv(root/'trajectory_tmem184b_tissue_intervals.tsv',sep='\t',index=False)
    g=out[(~out.tissue.isin(BRAIN))&(out.series=='ENCODE')]
    print(len(g),g.tissue.nunique());print(g.sort_values('dna_change',ascending=False).head(10).round(2).to_string(index=False))
    print('crossings',g[g.upcross].round(2).to_string(index=False))
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path)
    args=parser.parse_args()
    if args.archive:extract(args.archive)
    analyze(HERE)
