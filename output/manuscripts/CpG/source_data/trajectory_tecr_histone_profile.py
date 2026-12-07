"""Profile stage-matched histone signal at the CpG, promoter and cassette neighborhoods."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
import pybigtools,fsspec
root=Path(__file__).resolve().parent
def run():
    cat=pd.read_table(root.parents[2]/'metadata/files.tsv',low_memory=False)
    m=pd.concat([pd.read_table(root.parent/n) for n in ['histone_manifest.tsv','extended_histones/histone_manifest.tsv','daily_transcript_e145_histone_manifest.tsv']]).drop_duplicates('file')
    m=m[m.mark.isin(['H3K27ac','H3K4me3','H3K36me3','H3K27me3','H3K4me1','H3K9me3']) & m.tissue.isin(['hindbrain','midbrain','forebrain'])]
    m=m.merge(cat[['file_accession','relative_path','measurement']],left_on='file',right_on='file_accession',how='left',validate='one_to_one')
    assert len(m)==252 and m.groupby(['mark','tissue','age']).biosample.nunique().eq(2).all()
    def one(r):
        loc=root.parents[2]/str(r.relative_path)
        with ExitStack() as stack:
            source=str(loc) if loc.is_file() else stack.enter_context(fsspec.open(r.url,'rb',block_size=131072).open())
            bw=stack.enter_context(pybigtools.open(source))
            low=83571000;high=83624000
            raw=np.asarray(bw.values('chr8',low,high,fillna=np.nan))
        rows=[]
        for a,b,feature in [(s,s+250,'profile') for s in range(low,high,250)]+[(s-250,s+251,n) for s,n in [(83622279,'CpG'),(83594480,'leader_starts'),(83608081,'outer_starts'),(83573432,'cassette')]]:
            y=raw[a-low:b-low];covered=np.isfinite(y).mean()
            rows.append(dict(start=a,end=b,feature=feature,covered=covered,signal=np.nanmean(y) if covered>=.8 else np.nan,
                             age=r.age,tissue=r.tissue,biosample=r.biosample,file=r.file,mark=r.mark,url=r.url,experiment=r.experiment,noncompliant=r.noncompliant))
        return rows
    path=root/'trajectory_tecr_histone_profile.tsv.gz'
    cached=pd.read_table(path) if path.exists() else pd.DataFrame(columns=['file'])
    todo=m[~m.file.isin(cached.file)]
    with ThreadPoolExecutor(6) as pool:new=pd.DataFrame([v for rows in pool.map(one,todo.itertuples()) for v in rows])
    out=pd.concat([cached,new],ignore_index=True)
    assert set(out.file)==set(m.file) and not out.duplicated(['file','feature','start']).any()
    out.to_csv(root/'trajectory_tecr_histone_profile.tsv.gz',sep='\t',index=False)
    print(m.measurement.value_counts(dropna=False))
    z=out[out.feature!='profile'].groupby(['mark','feature']).signal.agg(['min','median','max','count']);print(z.round(2))
if __name__=='__main__':run()
