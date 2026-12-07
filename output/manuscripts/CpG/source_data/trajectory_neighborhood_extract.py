"""Read transcript TPM for the seven genes with an outer start within 50 kb of the Tecr dyad."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip,io,re
import pandas as pd
from trajectory_exchange_external_extract import URL,ETAG
root=Path(__file__).resolve().parent
genes=pd.read_table(root/'trajectory_tecr_nearby_genes.tsv')
names=genes.set_index(genes.gene_id.str.split('.').str[0]).gene.to_dict()
def encode():
    m=pd.concat([pd.read_table(root/f) for f in ['trajectory_tecr_transcripts.tsv','trajectory_tecr_midbrain_transcripts.tsv']])
    m=m[m.tissue.isin(['forebrain','hindbrain','midbrain'])].drop_duplicates('file')
    pattern=re.compile(b'\t(?:'+b'|'.join(re.escape(s.encode()) for s in genes.gene_id)+b')\t')
    def one(r):
        path=root.parents[2]/r.source
        with (gzip.open if path.suffix=='.gz' else open)(path,'rb') as f:
            header=f.readline();buf=b''.join(line for line in f if pattern.search(line))
        v=pd.read_table(io.BytesIO(header+buf))
        return v.assign(sample=r.file,tissue=r.tissue,stage=r.source.split('/')[1],md5=r.md5)[['sample','tissue','stage','md5','gene_id','transcript_id','TPM']]
    with ThreadPoolExecutor(5) as pool:out=pd.concat(pool.map(one,m.itertuples()))
    assert set(out.gene_id)==set(genes.gene_id) and out['sample'].nunique()==48
    out.to_csv(root/'trajectory_neighborhood_encode.tsv.gz',sep='\t',index=False)
def external():
    import fsspec,h5py
    m=pd.read_table(root/'trajectory_exchange_external_tpm.tsv').drop_duplicates('gsm')
    m=m[m.tissue.isin(['forebrain','midbrain','hindbrain'])]
    with fsspec.open(URL,'rb',block_size=262144,cache_type='blockcache',headers={'If-Match':ETAG}).open() as remote,h5py.File(remote) as h:
        samples=pd.Index(h['meta/samples/geo_accession'].asstr()[:])
        tx=pd.DataFrame(dict(transcript_id=h['meta/transcripts/ensembl_id'].asstr()[:],gene_id=h['meta/transcripts/ensembl_gene'].asstr()[:]))
        tx=tx[tx.gene_id.isin(names)];assert tx.transcript_id.is_unique
        assert set(genes[genes.gene.isin(['Dnajb1','Tecr'])].gene_id.str.split('.').str[0])<=set(tx.gene_id)
        rows=[]
        for r in m.itertuples():
            col=samples.get_loc(r.gsm)
            assert h['meta/samples/title'].asstr()[col]==r.title
            rows.append(tx.assign(sample=r.gsm,tissue=r.tissue,stage=r.stage,TPM=h['data/expression'][tx.index.to_numpy(),col]))
    out=pd.concat(rows)
    out.to_csv(root/'trajectory_neighborhood_external.tsv.gz',sep='\t',index=False)
    print('Missing external models:',set(names)-set(out.gene_id))
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:
        for job in [pool.submit(encode),pool.submit(external)]:job.result()
