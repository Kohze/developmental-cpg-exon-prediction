"""Check the full-length coding models against the separately distributed GENCODE M21 protein FASTA."""
import gzip,io,hashlib
from pathlib import Path
import pandas as pd
import requests
root=Path(__file__).resolve().parent
url='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M21/gencode.vM21.pc_translations.fa.gz'
models=pd.read_table(root/'trajectory_tmem184b_coding_models.tsv').query('complete').set_index('transcript')
def run():
    path=root/'trajectory_tmem184b_published_proteins.tsv'
    if not path.exists():
        r=requests.get(url,timeout=60);r.raise_for_status()
        records=[]
        for rec in gzip.decompress(r.content).decode().split('>')[1:]:
            title,*lines=rec.splitlines()
            for tx in models.index:
                if tx in title.split('|'):
                    records.append(dict(tx=tx,header=title,protein=''.join(lines),url=url,archive_sha256=hashlib.sha256(r.content).hexdigest()))
        pd.DataFrame(records).to_csv(path,sep='\t',index=False)
    store=pd.read_table(path).set_index('tx').reindex(models.index)
    assert len(models)==3 and models.protein.eq(store.protein).all()
    print('All three complete coding translations match the separately distributed FASTA.')
if __name__=='__main__':run()
