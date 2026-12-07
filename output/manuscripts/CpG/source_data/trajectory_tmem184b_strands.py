"""Check forward and reverse strand BED records at the Tmem184b-associated dyad."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
POS=79354783
def extract(project):
    manifest=HERE/'trajectory_tmem184b_bed_manifest.tsv'
    if not manifest.exists():
        d=pd.read_table(project/'analysis/tissue_switches/all_switches_dec01/wgbs_manifest.tsv')
        d=d[d.tissue.isin(['hindbrain','midbrain','forebrain']) & d.stage.str.fullmatch(r'embryonic 1[0-6]\.5 days')].copy()
        d['stage']='E'+d.stage.str.split().str[1]
        d[['file_accession','tissue','stage','biosample','relative_path','md5','bytes','download_url']].to_csv(manifest,sep='\t',index=False)
    m=pd.read_table(manifest)
    assert len(m)==42 and m.groupby(['tissue','stage']).size().eq(2).all()
    cache=Path(tempfile.gettempdir())/'encode_tmem184b_strand_rows'
    cache.mkdir(exist_ok=True)
    def read(row):
        src=project/row.relative_path
        assert src.stat().st_size==row.bytes
        cached=cache/f'{row.md5}_{src.stat().st_mtime_ns}_{POS}.txt'
        if not cached.exists():
            records=[]
            carry=b''
            with src.open('rb',buffering=8<<20) as raw,gzip.GzipFile(fileobj=raw) as stream:
                while True:
                    chunk=stream.read(2<<20)
                    block=carry+chunk
                    if chunk:
                        block,carry=block.rsplit(b'\n',1)
                    if b'chr15\t7935478' in block:
                        for line in block.splitlines():
                            if line.startswith((b'chr15\t79354783\t',b'chr15\t79354784\t')):
                                f=line.split(b'\t')
                                if int(f[1])-(f[5]==b'-')==POS:
                                    assert f[11]==b'CG' and int(f[2])==int(f[1])+1
                                    records.append(line.decode())
                    if len(records)==2 or not chunk:break
                    last=block.rstrip().rsplit(b'\n',1)[-1].split(b'\t',2)
                    if last[0]==b'chr15' and int(last[1])>POS+1:break
            assert records
            cached.write_text('\n'.join(records))
        return [dict(accession=row.file_accession,biosample=row.biosample,tissue=row.tissue,stage=row.stage,
                     strand=f[5],depth=int(f[9]),pct=float(f[10])) for line in cached.read_text().splitlines() for f in [line.split('\t')]]
    rows=[]
    with ThreadPoolExecutor(4) as pool:
        for i,v in enumerate(pool.map(read,m.itertuples()),1):
            rows.extend(v);print(i,len(m),flush=True)
    pd.DataFrame(rows).to_csv(HERE/'trajectory_tmem184b_bed_strands.tsv',sep='\t',index=False)

def summarize(root):
    d=pd.read_table(root/'trajectory_tmem184b_bed_strands.tsv')
    assert not d.duplicated(['biosample','strand']).any()
    key=['tissue','stage','biosample']
    d['protected']=d.depth*d.pct
    grouped=d.groupby(key)
    pooled=grouped.protected.sum()/grouped.depth.sum()
    full=pd.read_table(root/'trajectory_tmem184b_region_calls.tsv.gz').query('pos0==@POS').set_index(key)
    assert len(full)==len(pooled)==42 and np.allclose(pooled,full.meth.reindex(pooled.index))
    strands=d.pivot(index=key,columns='strand',values='pct').reindex(pooled.index)
    strand_depth=d.pivot(index=key,columns='strand',values='depth').reindex(pooled.index)
    values=strands.assign(pooled=pooled,equal=strands.mean(axis=1,skipna=False))
    rows=[]
    for tissue,target in [('hindbrain','E13.5'),('midbrain','E13.5'),('forebrain','E14.5')]:
        for mode in values.columns:
            v=values.xs(tissue).get(mode)
            mean=v.groupby('stage').mean().where(v.groupby('stage').count()==2)
            diff=mean.diff()
            before='E'+str(float(target[1:])-1)
            differences=v.xs(target).dropna().to_numpy()[:,None]-v.xs(before).dropna().to_numpy()[None,:]
            rows.append(dict(tissue=tissue,mode=mode,target=target,change=diff[target],
                             positive_pairs=(differences>0).sum(),pairs=differences.size,
                             rank=1+(diff>diff[target]+1e-8).sum() if np.isfinite(diff[target]) else np.nan,
                             observed_intervals=diff.count(),specimens=v.count()))
    summary=pd.DataFrame(rows)
    summary.to_csv(root/'trajectory_tmem184b_bed_summary.tsv',sep='\t',index=False)
    print(summary.round(2).to_string(index=False),strand_depth.min(),flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project',type=Path)
    args=parser.parse_args()
    if args.project:extract(args.project)
    summarize(HERE)
