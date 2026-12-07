"""Measure the Tmem184b exon and regional methylation in separate E15.5 cortical cell studies."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import sys
ROOT=Path(__file__).resolve().parent
def run(root):
    event='ENSMUSG00000009035.15:79362885-79363657-79363678-79365284'
    dna=root/'trajectory_tmem184b_sorted_dna.tsv.gz'
    rna=root/'trajectory_tmem184b_sorted_rna.tsv'
    if not dna.exists():
        sys.path.insert(0,str(root.parent))
        from cartilage import CHROMS,SCALE,translate,gather
        sites=pd.read_table(root/'trajectory_tmem184b_region_timing.tsv').pos0.unique()
        mapped=translate(np.sort(CHROMS['15']*SCALE+sites))
        assert len(mapped)==len(sites)
        sources=pd.read_table(root.parent/'sorted_cortex_wgbs_sources.tsv')
        def extract(r):
            path=root.parent/'all_switches_dec01/sorted_cortical_source_files'/r.Name
            assert path.stat().st_size==r.Size
            v=gather(path,mapped).drop(columns='condition')
            return v.assign(cell=r.cell,url=r.url,pos0=v.mm10%SCALE)
        with ThreadPoolExecutor(4) as pool:out=pd.concat(pool.map(extract,sources.itertuples()))
        out.to_csv(dna,sep='\t',index=False)
    if not rna.exists():
        reads=pd.read_table(root.parent/'all_switches_dec01/daily_sorted_and_tet3_rna_specimens.tsv.gz').query("study=='SRP102347' and event==@event").copy()
        for b in ['left','right']:
            den=reads[b+'_inc']+reads[b+'_skip']
            reads[b+'_usage']=100*reads[b+'_inc']/den
        reads['usage']=(reads.left_usage+reads.right_usage)/2
        assert len(reads)==4
        reads.to_csv(rna,sep='\t',index=False)
    v=pd.read_table(dna)
    v['depth']=v.m+v.u
    v['pct']=100*v.m/v.depth.where(v.depth>0)
    print(v[v.pos0.eq(79354783)][['gsm','cell','depth','pct']].round(2).to_string(index=False))
    print(pd.read_table(rna)[['sample_title','usage','left_inc','left_skip','right_inc','right_skip']].round(2).to_string(index=False))
if __name__=='__main__':run(ROOT)
