"""Recover strand records from ENCODE BED files under the supplied dataset root.

Use --summarize to re-evaluate the distributed strand records without the BED archive.
"""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import gzip,re,sys,json,tempfile
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
PROJECT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 and sys.argv[1]!='--summarize' else HERE.parents[2]
SITES={'A':165327488,'B':165327674,'C':165327694}
STAGES=[f'E{x}.5' for x in range(10,17)]+['P0']
# Only lines beginning at one of the six genomic starts can represent the three dyads.
starts=sorted({p+i for p in SITES.values() for i in [0,1]})
pattern=re.compile(rb'^chr2\t(?:'+b'|'.join(str(p).encode() for p in starts)+rb')\t[^\n]*',re.M)
def extract(row):
    bed=PROJECT/row.relative_path
    records={}
    with bed.open('rb',buffering=16<<20) as raw, gzip.GzipFile(fileobj=raw) as stream:
        carry=b''
        while True:
            chunk=stream.read(4<<20)
            data=carry+chunk
            if chunk:
                data,carry=data.rsplit(b'\n',1)
                data+=b'\n'
            for hit in (pattern.finditer(data) if b'chr2\t165327' in data else ()):
                fields=hit[0].split(b'\t')
                start=int(fields[1]);strand=fields[5].decode()
                pos=start-(strand=='-')
                if pos not in SITES.values():continue
                assert int(fields[2])==start+1 and fields[11]==b'CG'
                key=(pos,strand);assert key not in records
                records[key]=(int(fields[9]),float(fields[10]))
            if len(records)==6 or not chunk:break
            # ENCODE BED records are coordinate-sorted within chromosome.
            last=data.rstrip(b'\n').rsplit(b'\n',1)[-1].split(b'\t',2)
            if last[0]==b'chr2' and int(last[1])>starts[-1]:break
    results=[]
    for site,pos in SITES.items():
        for strand in ['+','-']:
            depth,pct=records.get((pos,strand),(0,np.nan))
            results.append(dict(site=site,pos0=pos,strand=strand,tissue=row.tissue,stage=row.stage,biosample=row.biosample,file=row.file_accession,relative_path=row.relative_path,depth=depth,pct=pct))
    return results

def run():
    source=(HERE/'trajectory_elmo2_bed_manifest.tsv' if HERE.name=='source_data' else PROJECT/'analysis/tissue_switches/all_switches_dec01/wgbs_manifest.tsv')
    manifest=pd.read_table(source)
    manifest.stage=manifest.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
    samples=manifest[manifest.tissue.isin(['forebrain','midbrain'])&manifest.stage.isin(STAGES)]
    assert len(samples)==32
    if HERE.name!='source_data':
        samples[['file_accession','tissue','stage','biosample','relative_path','bytes','md5','download_url']].to_csv(HERE/'trajectory_elmo2_bed_manifest.tsv',sep='\t',index=False)
    cache=Path(tempfile.gettempdir())/'encode_elmo2_bed_audit'
    cache.mkdir(exist_ok=True)
    def cached(row):
        info=(PROJECT/row.relative_path).stat()
        assert info.st_size==row.bytes
        f=cache/(f'{row.md5}_{info.st_size}_{info.st_mtime_ns}_ABC.json')
        if not f.exists():
            values=extract(row)
            assert len(values)==6 and any(x['depth']>0 for x in values)
            temp=f.with_suffix('.partial')
            temp.write_text(json.dumps(values),'utf8')
            temp.replace(f)
        return json.loads(f.read_text('utf8'))
    records=[]
    with ThreadPoolExecutor(3) as pool:
        for i,batch in enumerate(pool.map(cached,samples.itertuples()),1):
            records.extend(batch)
            print(f"{i}/{len(samples)} {batch[0]['file']}",flush=True)
    d=pd.DataFrame(records)
    d.to_csv(HERE/'trajectory_elmo2_bed_strands.tsv',sep='\t',index=False)
    summarize(d)

def summarize(d):
    reference=pd.read_table(HERE/'trajectory_elmo2_window_specimens.tsv')
    summaries=[]
    for mode in ['combined','equal_strands','+','-']:
        for minimum in [1,5,10,20]:
            for site in ['A','B','C','AB']:
                m=d[d.site.isin(list(site))].copy()
                if mode in ['+','-']:m=m[m.strand==mode]
                m['weight']=m.depth*m.pct
                groups=['site','tissue','stage','biosample']
                g=m.groupby(groups)
                if mode=='equal_strands':
                    u=g.pct.mean().where(g.depth.min()>=minimum)
                else:
                    depth=g.depth.sum()
                    u=(g.weight.sum()/depth).where(depth>=minimum)
                u=u.unstack('site').reindex(columns=list(site)).mean(axis=1,skipna=False).dropna().rename('value').reset_index()
                if mode=='combined' and minimum==5:
                    expected=reference[reference.feature==site]
                    chk=u.merge(expected,left_on=['tissue','stage','biosample'],right_on=['tissue','stage','specimen'],validate='one_to_one')
                    assert len(chk)==len(u)==len(expected)==32 and np.allclose(chk.value_x,chk.value_y)
                for t in ['forebrain','midbrain']:
                    r=u[u.tissue==t]
                    for window,stages in [('replicated',STAGES[1:-1]),('embryonic',STAGES[:-1])]:
                        vals=[r.loc[r.stage==s,'value'].values for s in stages]
                        row=dict(site=site,mode=mode,minimum_depth=minimum,tissue=t,window=window,counts=','.join(str(len(v)) for v in vals),complete=all(len(v)==2 for v in vals))
                        if row['complete']:
                            j=stages.index('E11.5' if t=='forebrain' else 'E12.5')
                            def margin(x):
                                v=-np.diff(x);return v[j]-max(0,np.abs(np.delete(v,j)).max())
                            row['mean_margin']=margin([v.mean() for v in vals])
                            row['choices_matching']=sum(margin(p)>1e-8 for p in product(*vals))
                        summaries.append(row)
    out=pd.DataFrame(summaries)
    out.to_csv(HERE/'trajectory_elmo2_bed_sensitivity.tsv',sep='\t',index=False)
    print('raw records and depths',len(d),d.depth.min(),d.depth.max())
    print(out[out.site.isin(['B','AB'])&(out.minimum_depth==5)].round(2).to_string(index=False))
if __name__=='__main__':
    if '--summarize' in sys.argv:summarize(pd.read_table(HERE/'trajectory_elmo2_bed_strands.tsv'))
    else:run()
