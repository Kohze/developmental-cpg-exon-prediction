"""Evaluate external RNA forecasts after selecting moving intervals in ENCODE RNA alone."""
import numpy as np
import pandas as pd
from trajectory_test import HERE,gene_average,contrast

def run():
    keys=['gene','event','fid','tissue','step']
    enc=pd.read_table(HERE/'trajectory_predictions.tsv.gz')
    ext=pd.read_table(HERE/'external_trajectory_predictions.tsv.gz')
    matched=enc.merge(ext,on=keys,suffixes=('_enc','_ext'),validate='one_to_one')
    assert np.allclose(matched.local_pred_enc,matched.local_pred_ext)
    matched['rna_error']=(matched.observed_enc-matched.observed_ext).abs()
    cols=['local_error_ext','control_error_ext','zero_error_ext','rna_error']
    results=[];bygene=[]
    for subset,v in [('all',matched),('strong',matched[matched.strong_enc]),('other',matched[~matched.strong_enc]),('strong_unflagged',matched[matched.strong_enc&~matched.flagged_enc&~matched.flagged_ext])]:
        by=gene_average(v,cols)
        bygene.append(by.reset_index().assign(subset=subset))
        for comp in cols[1:]:
            delta=by[cols[0]]-by[comp]
            effect,lo,hi=contrast(delta)
            results.append(dict(subset=subset,comparator=comp,genes=len(by),rows=len(v),intervals=len(v.drop_duplicates(['event','tissue','step'])),local=by[cols[0]].mean(),other=by[comp].mean(),difference=effect,lo=lo,hi=hi))
    out=pd.DataFrame(results)
    out.to_csv(HERE/'trajectory_moving_intervals_summary.tsv',sep='\t',index=False)
    pd.concat(bygene).to_csv(HERE/'trajectory_moving_intervals_genes.tsv',sep='\t',index=False)
    print(out.round(2).to_string(index=False))
if __name__=='__main__':run()
