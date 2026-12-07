"""Audit protected CpGs on individual source WGBS fragments at the staggered Elmo2 event."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from itertools import combinations
from pathlib import Path
import sys
import pandas as pd
R=Path(__file__).resolve().parent
A=R.parent
sys.path.insert(0,str(A))
from cpg_molecule_patterns import fetch_json
from wgbs_fragments import RemoteBam,fragment_calls
SITES=(165327488,165327674,165327694)
def main():
    beds=pd.read_table(A/'all_switches_dec01/wgbs_manifest.tsv')
    beds=beds[beds.tissue.isin(['forebrain','midbrain','hindbrain'])].copy()
    beds=beds[beds.stage.isin([f'embryonic {a}.5 days' for a in range(11,17)])]
    sources=pd.concat([pd.read_table(A/f) for f in ['cpg_fragment_cache/bam_sources.tsv','col2a1_fragment_holdout/bam_sources.tsv']]).drop_duplicates('bed').set_index('bed')
    cache=A/'elmo2_phasing_cache';cache.mkdir(exist_ok=True)
    def one(r):
        if r.file_accession in sources.index:
            rec=sources.loc[r.file_accession];bam,url,size=rec.bam,rec.url,rec['size']
        else:
            exp=fetch_json(f'https://www.encodeproject.org/experiments/{r.experiment}/')
            files={f['accession']:f for f in exp['files']};bed=files[r.file_accession]
            bamrec,=[files[p.split('/')[2]] for p in bed['derived_from'] if p.split('/')[2] in files and files[p.split('/')[2]]['file_format']=='bam' and files[p.split('/')[2]]['assembly']=='mm10']
            bam,url,size=bamrec['accession'],bamrec['cloud_metadata']['url'],bamrec['file_size']
        path=cache/(bam+'.bam')
        if not path.exists():
            remote=RemoteBam(url,int(size))
            with closing(remote.session):blob=remote.slice('chr2',min(SITES)-1,max(SITES)+2)
            tmp=path.with_suffix('.part');tmp.write_bytes(blob);tmp.replace(path)
        calls=fragment_calls(path.read_bytes(),'chr2',SITES,by_strand=True)
        counts=Counter((strand,''.join(str(positions.get(s,'.')) for s in SITES)) for strand,positions in calls if positions)
        print(r.file_accession,len(calls),flush=True)
        meta=dict(tissue=r.tissue,biosample=r.biosample,age=float(r.stage.split()[1]),bed=r.file_accession,bam=bam,url=url,size=size,flag=r.experiment_flags)
        return meta,[dict(**meta,strand=k[0],pattern=k[1],fragments=n) for k,n in counts.items()]
    with ThreadPoolExecutor(6) as pool:records=list(pool.map(one,beds.itertuples()))
    m=pd.DataFrame([r for r,g in records]);assert len(m)==36 and m.biosample.is_unique
    m.to_csv(R/'trajectory_elmo2_fragment_manifest.tsv',sep='\t',index=False)
    z=pd.DataFrame([v for _,g in records for v in g]);z.to_csv(R/'trajectory_elmo2_fragment_states.tsv',sep='\t',index=False)
    rows=[]
    for r in m.itertuples():
        g=z[z.bam==r.bam]
        for num in (1,2,3):
            for ix in combinations(range(3),num):
                v=Counter()
                for s in g.itertuples():
                    k=''.join(s.pattern[i] for i in ix)
                    if '.' not in k:v[k]+=s.fragments
                n=sum(v.values())
                rows.append(dict(tissue=r.tissue,age=r.age,biosample=r.biosample,bam=r.bam,sites=''.join('ABC'[i] for i in ix),n=n,**{'s'+k:v[k] for k in ['0','1','00','01','10','11','000','111']}))
    out=pd.DataFrame(rows);out.to_csv(R/'trajectory_elmo2_fragment_counts.tsv',sep='\t',index=False)
    print(out[out.sites=='AB'].groupby(['tissue','age'])[['n','s00','s01','s10','s11']].sum())
if __name__=='__main__':main()
