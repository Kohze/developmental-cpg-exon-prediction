"""Extract the original RSEM records for all annotated Tecr transcripts in the three tissues."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip,io
import pandas as pd
ROOT=Path(__file__).resolve().parent
A=ROOT.parent/'all_switches_dec01'
def main(tissues=('forebrain','hindbrain','liver'), output='trajectory_tecr_transcripts.tsv'):
    event=pd.read_table(ROOT/'trajectory_opposed_paths.tsv').query("gene=='Tecr'").event.unique().item()
    ann=pd.read_table(A/'event_index.tsv.gz').set_index('event').loc[event]
    group={tx:label for col,label in [('route_a','include'),('route_b','skip')] for tx in ann[col].split(',')}
    m=pd.read_table(A/'rna_manifest.tsv')
    m=m[(m.tissue.isin(tissues))&(m.assay==ann.get('assay','polyA plus RNA-seq'))]
    m=m[m.stage.str.match(r'embryonic 1[0-6]\.5 days|postnatal 0 days')].copy()
    def one(row):
        f=ROOT.parents[2]/row.relative_path
        assert f.stat().st_size==row.bytes
        with (gzip.open if f.suffix=='.gz' else open)(f,'rb') as stream:
            header=stream.readline();key=ann.gene_id.encode()
            lines=[line for line in stream if key in line]
        d=pd.read_table(io.BytesIO(header+b''.join(lines))).query('gene_id==@ann.gene_id').copy()
        assert len(d)>1 and d.transcript_id.is_unique
        d['route']=d.transcript_id.map(group).fillna('other')
        return d.assign(event=event,tissue=row.tissue,stage=row.stage,biosample=row.biosample,file=row.file_accession,source=row.relative_path,md5=row.md5,experiment_flags=row.experiment_flags)
    with ThreadPoolExecutor(4) as pool:out=pd.concat(pool.map(one,m.itertuples()))
    out.to_csv(ROOT/output,sep='\t',index=False)
    print(out.groupby('route').transcript_id.nunique(),out.file.nunique())
if __name__=='__main__':main()
