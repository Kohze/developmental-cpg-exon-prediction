"""Read Tecr abundance from the archived ARCHS4 mouse transcript matrix for the external fetal RNA samples."""
import gzip,re
from pathlib import Path
import fsspec,h5py,pandas as pd,requests
ROOT=Path(__file__).resolve().parent
URL='https://s3.dev.maayanlab.cloud/archs4/files/mouse_tpm_v2.latest.h5'
ETAG='"8034bcded3b82097304d8b1ff389ae84-3336"'
def main():
    import sys
    sys.path.insert(0,str(ROOT.parent))
    from granule_transcript_routes import annotation
    panel=pd.read_table(ROOT/"external_all_stage_counts.tsv.gz").query("event=='ENSMUSG00000031708.16:83573323-83573410-83573455-83573870'").drop_duplicates("event")
    assert len(panel)==1
    annotation(panel).to_csv(ROOT/"trajectory_tecr_external_annotation.tsv",sep="\t",index=False)
    response=requests.get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE100nnn/GSE100685/soft/GSE100685_family.soft.gz',timeout=50);response.raise_for_status()
    rows=[]
    for rec in gzip.decompress(response.content).decode().split('^SAMPLE = ')[1:]:
        title=re.search('!Sample_title = (.+)',rec)[1].strip()
        match=re.fullmatch(r'RNA (E1[0-6]\.5|P0) (forebrain|hindbrain|liver) r([12])',title)
        if match:rows.append(dict(gsm=rec.splitlines()[0].strip(),title=title,stage=match[1],tissue=match[2],rep=int(match[3])))
    m=pd.DataFrame(rows)
    assert m.gsm.is_unique and len(m)>30
    with fsspec.open(URL,'rb',block_size=262144,cache_type='blockcache',headers={'If-Match':ETAG}).open() as remote,h5py.File(remote) as h:
        samples=pd.Index(h['meta/samples/geo_accession'].asstr()[:]);cols=samples.get_indexer(m.gsm)
        tx=pd.DataFrame(dict(transcript=h['meta/transcripts/ensembl_id'].asstr()[:],gene=h['meta/transcripts/ensembl_gene'].asstr()[:]))
        tx=tx[tx.gene=='ENSMUSG00000031708'];assert tx.transcript.is_unique and len(tx)>1
        data=[];assert min(cols)>=0 and samples.is_unique
        for row,col in zip(m.itertuples(),cols):
            assert h['meta/samples/title'].asstr()[int(col)]==row.title
            data.append(tx.assign(tpm=h['data/expression'][tx.index.to_numpy(),int(col)],gsm=row.gsm,tissue=row.tissue,stage=row.stage,rep=row.rep,title=row.title))
    pd.concat(data).to_csv(ROOT/'trajectory_tecr_external_tpm.tsv',sep='\t',index=False)
    print(len(m),'libraries',len(tx),'Tecr transcripts')
if __name__=='__main__':main()
