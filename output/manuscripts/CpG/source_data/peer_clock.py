"""Compare a tissue's interval change with contemporaneous changes at the same event elsewhere."""
import numpy as np
import pandas as pd
from trajectory_test import HERE,gene_average,contrast


def calculate(prefix):
    table=pd.read_table(HERE/(prefix+'trajectory_predictions.tsv.gz'))
    records=[]
    for _,g in table.groupby(['fid','step']):
        assert g.tissue.is_unique
        if len(g)<3:continue
        for row in g.itertuples():
            peers=g[g.tissue!=row.tissue]
            assert row.discovery not in set(peers.tissue)
            ref=peers.observed.mean()
            records.append(dict(gene=row.gene,event=row.event,fid=row.fid,tissue=row.tissue,step=row.step,
                peers=len(peers),observed=row.observed,peer=ref,local=row.local_pred,control=row.control_pred,
                local_adjusted=ref+row.local_pred-peers.local_pred.mean(),
                control_adjusted=ref+row.control_pred-peers.control_pred.mean(),
                flagged=row.flagged or peers.flagged.any()))
    d=pd.DataFrame(records)
    # Fit the methylation correction on other genes, weighting each hierarchy level equally.
    keys=['gene','event','tissue','step']
    weight=np.ones(len(d))
    for ix,key in enumerate(keys[1:],1):
        weight/=d.groupby(keys[:ix])[key].transform('nunique').to_numpy()
    weight/=d.groupby(keys).fid.transform('size').to_numpy()
    assert np.allclose(pd.Series(weight,index=d.index).groupby(d.gene).sum(),1)
    for m in ['local','control']:
        delta=d[m+'_adjusted']-d.peer
        a=pd.DataFrame({'xy':weight*delta*(d.observed-d.peer),'xx':weight*delta**2,'gene':d.gene}).groupby('gene').sum()
        rem=a.sum()-a
        coef=(rem.xy/rem.xx).clip(0,1)
        d[m+'_coef']=d.gene.map(coef)
        d[m+'_shrunk']=d.peer+d[m+'_coef']*delta
    models=['local_shrunk','control_shrunk','peer','local','control','local_adjusted','control_adjusted']
    for model in models:d[model+'_error']=(d[model].clip(-100,100)-d.observed).abs()
    d['zero_error']=d.observed.abs()
    d.to_csv(HERE/(prefix+'peer_clock_predictions.tsv.gz'),sep='\t',index=False)
    cols=[m+'_error' for m in models]+['zero_error']
    out=[]
    for group,v in [('all',d),('all_unflagged',d[~d.flagged])]:
        if v.empty:continue
        a=gene_average(v,cols)
        for m,b in [('local_shrunk','peer'),('local_shrunk','control_shrunk'),('peer','zero'),('peer','local'),('local_adjusted','peer'),('control_adjusted','peer'),('local_adjusted','control_adjusted')]:
            effect,lo,hi=contrast(a[m+'_error']-a[b+'_error'])
            out.append(dict(subset=group,genes=len(a),observations=len(v),tissues=v.tissue.nunique(),model=m,baseline=b,
                mae=a[m+'_error'].mean(),baseline_mae=a[b+'_error'].mean(),difference=effect,lo=lo,hi=hi))
    z=pd.DataFrame(out);z.to_csv(HERE/(prefix+'peer_clock_summary.tsv'),sep='\t',index=False)
    print(prefix,z.head().round(3).to_string(index=False))
if __name__=='__main__':
    for prefix in ['', 'external_']:calculate(prefix)
