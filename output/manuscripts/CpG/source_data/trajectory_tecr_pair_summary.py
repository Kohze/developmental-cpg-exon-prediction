"""Resolve protection at neighboring CpGs into paired states on individual WGBS fragments."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def run():
    data=pd.read_table(root/'trajectory_tecr_fragment_patterns.tsv',dtype={'pattern':str})
    assert data.sites.nunique()==1
    positions=list(map(int,data.sites.iloc[0].split(',')))
    rows=[]
    for (tissue,age,biosample),g in data.groupby(['tissue','age','biosample']):
        for neighbor in [83622271,83622230]:
            # Order states as neighbor, nominated site.
            pair=g.pattern.str[positions.index(neighbor)]+g.pattern.str[positions.index(83622279)]
            counts=g.groupby(pair).n.sum().reindex(['00','01','10','11'],fill_value=0)
            n=counts.sum()
            rows.append(dict(tissue=tissue,age=age,biosample=biosample,neighbor=neighbor,n=n,
                             **{'n'+key:int(v) for key,v in counts.items()},
                             **{'p'+key:100*v/n if n else np.nan for key,v in counts.items()}))
    s=pd.DataFrame(rows)
    s.to_csv(root/'trajectory_tecr_pair_states.tsv',sep='\t',index=False)
    m=s.groupby(['neighbor','tissue','age'])[['p00','p01','p10','p11']].mean()
    changes=[]
    for neighbor in s.neighbor.unique():
        for tissue,end in [('hindbrain',12.5),('midbrain',13.5),('forebrain',14.5)]:
            if tissue not in s.tissue.values:continue
            g=s[(s.neighbor==neighbor)&(s.tissue==tissue)&s.age.isin([end-1,end])]
            if g.n.min()==0:continue
            delta=m.loc[(neighbor,tissue,end)]-m.loc[(neighbor,tissue,end-1)]
            changes.append(dict(neighbor=neighbor,tissue=tissue,end=end,min_depth=g.n.min(),max_depth=g.n.max(),
                                focal_change=delta.p01+delta.p11,neighbor_change=delta.p10+delta.p11,**delta.to_dict()))
    res=pd.DataFrame(changes)
    res.to_csv(root/'trajectory_tecr_pair_changes.tsv',sep='\t',index=False)
    print(res.round(2).to_string(index=False))
if __name__=='__main__':run()
