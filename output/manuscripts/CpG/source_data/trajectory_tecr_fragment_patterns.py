"""Read same-fragment CpG patterns near the upstream Tecr site in the two neural series."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
import sys
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from wgbs_fragments import RemoteBam,fragment_calls
anchor=83622279
def run():
    manifest=pd.read_table(root/'trajectory_elmo2_fragment_manifest.tsv')
    manifest=manifest[manifest.tissue.isin(['forebrain','hindbrain','midbrain'])]
    scores=pd.read_table(root/'trajectory_tecr_region_scores.tsv')
    sites=sorted(scores.loc[(scores.pos0-anchor).abs()<=65,'pos0'])
    cache=root/'tecr_alignment_slices'
    cache.mkdir(exist_ok=True)
    def one(r):
        path=cache/(r.bam+'.bam')
        if not path.exists():
            remote=RemoteBam(r.url,int(r.size))
            with closing(remote.session):blob=remote.slice('chr8',min(sites)-1,max(sites)+2)
            tmp=path.with_suffix('.part');tmp.write_bytes(blob);tmp.replace(path)
        calls=fragment_calls(path.read_bytes(),'chr8',sites,by_strand=True)
        counts=Counter((strand,''.join(str(pos.get(s,'.')) for s in sites)) for strand,pos in calls if pos)
        return [dict(tissue=r.tissue,biosample=r.biosample,bam=r.bam,age=r.age,sites=','.join(map(str,sites)),strand=strand,pattern=pattern,n=n) for (strand,pattern),n in sorted(counts.items())]
    with ThreadPoolExecutor(6) as pool:out=pd.DataFrame([v for rows in pool.map(one,manifest.itertuples()) for v in rows])
    assert out.biosample.nunique()==36
    out.to_csv(root/'trajectory_tecr_fragment_patterns.tsv',sep='\t',index=False)
    print(sites,out.n.sum())
if __name__=='__main__':run()
