"""Audit E14.5 WGBS provenance and compare flanking stages with a shared strain label."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
def run(root,archive):
    file=root/'trajectory_e145_strain_manifest.tsv'
    if archive:
        manifest=pd.read_table(archive/'wgbs_manifest.tsv')
        g=manifest[manifest.stage.str.fullmatch(r'embryonic 1[0-6]\.5 days')].copy()
        g['stage']='E'+g.stage.str.split().str[1]
        g[['tissue','stage','biosample','file_accession','donor_record','strain']].to_csv(file,sep='\t',index=False)
    m=pd.read_table(file)
    assert m.biosample.is_unique
    t=pd.read_table(root/'trajectory_tmem184b_tissue_dna.tsv').query('depth>=5').assign(locus='Tmem184b')
    t=t[t.tissue.isin(['forebrain','midbrain','hindbrain','limb'])]
    other=pd.read_table(root/'trajectory_tecr_region_calls.tsv.gz').query('pos0==83622279').rename(columns={'meth':'protection'}).assign(locus='Tecr')
    data=pd.concat([t,other]).merge(m,on=['biosample','tissue','stage'],validate='many_to_one')
    rows=[]
    for (locus,tissue),g in data.groupby(['locus','tissue']):
        for a,b in [('E13.5','E14.5'),('E14.5','E15.5'),('E13.5','E15.5')]:
            ga=g[g.stage==a];gb=g[g.stage==b]
            assert len(ga)==len(gb)==2
            diff=gb.protection.to_numpy()[:,None]-ga.protection.to_numpy()[None,:]
            rows.append(dict(locus=locus,tissue=tissue,start=a,end=b,
                             same_strain=ga.strain.unique().item()==gb.strain.unique().item(),
                             change=diff.mean(),minimum=diff.min(),maximum=diff.max()))
    results=pd.DataFrame(rows)
    results.to_csv(root/'trajectory_e145_strain_contrasts.tsv',sep='\t',index=False)
    print(results.query("tissue in ['forebrain','limb']").round(2).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path)
    run(ROOT,p.parse_args().archive)
