"""Use the independent pybigtools reader on the exact downloaded full-resolution data blocks."""
import argparse,hashlib,tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from nominate import OUT,put
import pybigtools

def verify(gsm):
    root=OUT/"lens_raw"
    records=pd.read_table(root/(gsm+"_indexed.tsv"))
    n=int(records.bytes.iloc[0])
    cache=Path(tempfile.gettempdir())/"cpg-lens-byte-cache"/gsm
    # Sparse scratch space avoids holding a full chromosome-indexed track in RAM.
    data=tempfile.TemporaryFile()
    data.truncate(n)
    for r in cache.iterdir():
        lo,hi=map(int,r.name.split("-"))
        raw=r.read_bytes()
        assert len(raw)==hi-lo
        data.seek(lo);data.write(raw)
    ranges=pd.read_table(root/(gsm+"_ranges.tsv"))
    for r in ranges.itertuples():
        data.seek(r.offset)
        assert hashlib.sha256(data.read(r.bytes)).hexdigest()==r.sha256
    data.seek(0)
    with pybigtools.open(data) as f:
        for r in records.itertuples():
            obs=list(f.records(r.chrom,r.pos0,r.pos0+2))
            vals=[]
            for p in (r.pos0,r.pos0+1):
                matched=[v for lo,hi,v in obs if lo<=p<hi]
                assert len(matched)<=1
                vals.append(matched[0] if matched else np.nan)
            np.testing.assert_allclose(vals,[r.ref_c,r.complementary_g],equal_nan=True,rtol=0,atol=1e-10)
    data.close()
    return records
if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--gsm")
    args=ap.parse_args()
    do=[args.gsm] if args.gsm else ["GSM"+str(i) for i in range(6596304,6596316)]
    obs=pd.concat([verify(g) for g in do],ignore_index=True)
    print("Independently decoded coordinates",len(obs)*2,"in",len(do),"BigWigs",flush=True)
    if not args.gsm:
        put(obs,"lens_dna_observations.tsv.gz")
        put(obs[["gsm","stage","tissue","rep","url","bytes","etag","modified","track_min","track_max"]].drop_duplicates(),"lens_dna_inputs.tsv")
        put(pd.concat([pd.read_table(OUT/"lens_raw"/(g+"_ranges.tsv")) for g in do]),"lens_requested_ranges.tsv.gz")
