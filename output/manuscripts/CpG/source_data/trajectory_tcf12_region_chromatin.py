"""Profile H3K27ac around the Tcf12 upstream pair across the embryonic series."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
import pybigtools
import fsspec
from trajectory_tcf12_region import HERE,SITE

def run():
    root=HERE.parents[2]
    cat=pd.read_table(root/'metadata/files.tsv',low_memory=False)
    m=pd.concat([pd.read_table(HERE.parent/x) for x in ['histone_manifest.tsv','daily_transcript_e145_histone_manifest.tsv']]).drop_duplicates('file')
    m=m[(m.mark=='H3K27ac') & m.tissue.isin(['hindbrain','midbrain'])].copy()
    m=m.merge(cat[['file_accession','relative_path']],left_on='file',right_on='file_accession',how='left',validate='one_to_one')
    assert len(m)==28 and m.groupby(['tissue','age']).size().eq(2).all()
    def one(r):
        loc=root/str(r.relative_path)
        with ExitStack() as stack:
            source=str(loc) if loc.is_file() else stack.enter_context(fsspec.open(r.url,'rb',block_size=131072).open())
            bw=stack.enter_context(pybigtools.open(source))
            left=SITE-2200
            raw=np.asarray(bw.values('chr9',left,SITE+2201,fillna=np.nan))
        rows=[]
        for start,end,region in [(SITE-100,SITE+101,'nominated'),(72155849,72156050,'dELS'), *[(a,a+100,'profile') for a in range(left,SITE+2200,100)]]:
            x=raw[start-left:end-left];good=np.isfinite(x)
            rows.append(dict(start=start,end=end,region=region,mean=x[good].mean() if good.mean()>=.8 else np.nan,covered=good.mean(),tissue=r.tissue,age=r.age,biosample=r.biosample,file=r.file,experiment=r.experiment,url=r.url))
        return pd.DataFrame(rows)
    with ThreadPoolExecutor(4) as pool:out=pd.concat(pool.map(one,m.itertuples()))
    out.to_csv(HERE/'trajectory_tcf12_region_h3k27ac.tsv.gz',sep='\t',index=False)
    print(out[out.region!='profile'].groupby(['tissue','age','region'])['mean'].mean().unstack().round(1))
if __name__=='__main__':run()
