"""Map the gain to GENCODE M21 features and recover total Maff and Tmem184b expression."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import io
import re
import pandas as pd
ROOT=Path(__file__).resolve().parent
SITE=79354783
def run(root):
    annotation=root/'trajectory_tmem184b_gene_features.tsv'
    if not annotation.exists():
        records=[]
        gtf=root.parent/'heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz'
        with gzip.open(gtf,'rt') as f:
            for line in f:
                if not any(f'gene_name "{g}"' in line for g in ['Maff','Tmem184b']):continue
                chrom,_,feat,start,end,_,strand,phase,tags=line.rstrip().split('\t')
                if feat not in ['gene','transcript','exon','CDS','UTR']:continue
                def attr(key):
                    v=re.search(fr'{key} "([^"]+)"',tags)
                    return v[1] if v else ''
                records.append(dict(gene=attr('gene_name'),gene_id=attr('gene_id'),tx=attr('transcript_id'),feature=feat,strand=strand,start=int(start)-1,end=int(end)))
        pd.DataFrame(records).to_csv(annotation,sep='\t',index=False)
    features=pd.read_table(annotation)
    print(features[(features.start<=SITE)&(features.end>SITE)].groupby(['gene','feature']).size())
    path=root/'trajectory_tmem184b_neighbor_expression.tsv.gz'
    if not path.exists():
        files=pd.concat([pd.read_table(root/f) for f in ['trajectory_tecr_transcripts.tsv','trajectory_tecr_midbrain_transcripts.tsv']])
        files=files[files.tissue.isin(['forebrain','hindbrain','midbrain'])].drop_duplicates('file')
        ids=dict(features[['gene_id','gene']].drop_duplicates().values)
        regex=re.compile(b'\t(?:'+b'|'.join(re.escape(s.encode()) for s in ids)+b')\t')
        def read(row):
            src=root.parents[2]/row.source
            with (gzip.open if src.suffix=='.gz' else open)(src,'rb') as f:
                header=f.readline();body=b''.join(line for line in f if regex.search(line))
            g=pd.read_table(io.BytesIO(header+body))
            return g.assign(file=row.file,source=row.source,md5=row.md5,stage=row.source.split('/')[1],tissue=row.tissue,gene=g.gene_id.map(ids))[['file','source','md5','stage','tissue','gene','transcript_id','TPM']]
        with ThreadPoolExecutor(5) as pool:out=pd.concat(pool.map(read,files.itertuples()))
        assert out.file.nunique()==48 and not out.duplicated(['file','transcript_id']).any()
        out.to_csv(path,sep='\t',index=False)
    d=pd.read_table(path)
    c=d.groupby(['gene','tissue','stage','file']).TPM.sum().groupby(['gene','tissue','stage']).mean().unstack()
    print(c.round(2))
    print(features[features.feature.eq('gene')].to_string(index=False))
if __name__=='__main__':run(ROOT)
