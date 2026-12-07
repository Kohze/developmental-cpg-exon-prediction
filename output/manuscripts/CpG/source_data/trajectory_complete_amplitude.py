"""Diagnose direction and amplitude in complete-course CpG forecasts."""
from pathlib import Path
import numpy as np
import pandas as pd

def shrinkage(train, column):
    # For |y-a*p|, each nonzero prediction weights its observed/predicted ratio by |p|.
    p=train[column]
    weight=p.abs()/train.groupby('gene').gene.transform('size')
    valid=weight>0
    ratios=(train.observed[valid]/p[valid]).sort_values()
    weights=weight.loc[ratios.index].cumsum()
    median=ratios.iloc[np.searchsorted(weights.to_numpy(),weights.iloc[-1]/2)]
    return float(np.clip(median,0.,1.))

def run(root):
    membership=pd.read_table(root/'trajectory_complete_stage_membership.tsv.gz')
    names=['ENCODE','GSE100685']
    datasets=[membership.merge(pd.read_table(root/file),on=list(membership),validate='one_to_one')
              for file in ['trajectory_predictions.tsv.gz','external_trajectory_predictions.tsv.gz']]
    records=[]
    for i,series in enumerate(names):
        for step,group in datasets[i].groupby('step'):
            reference=datasets[1-i].query('step==@step')
            for gene,d in group.groupby('gene'):
                train=reference[reference.gene!=gene]
                a=shrinkage(train,'local_pred')
                distant_scale=shrinkage(train,'control_pred')
                p=d.local_pred;y=d.observed
                original=d.local_error-y.abs()
                magnitude=(p.abs()-y.abs()).abs()-y.abs()
                scaled=(a*p-y).abs()-y.abs()
                records.append(dict(series=series,step=step,gene=gene,raw=original.mean(),
                                    aligned=magnitude.mean(),direction_penalty=(original-magnitude).mean(),
                                    transferred=scaled.mean(),scale=a, distant_transferred=((distant_scale*d.control_pred-y).abs()-y.abs()).mean()))
    genes=pd.DataFrame(records)
    genes.to_csv(root/'trajectory_complete_amplitude_genes.tsv.gz',sep='\t',index=False)
    summary=genes.groupby(['series','step']).agg(raw=('raw','mean'),aligned=('aligned','mean'),
        direction_penalty=('direction_penalty','mean'),transferred=('transferred','mean'),
        distant_transferred=('distant_transferred','mean'),min_scale=('scale','min'),max_scale=('scale','max'),median_scale=('scale','median')).reset_index()
    summary.to_csv(root/'trajectory_complete_amplitude.tsv',sep='\t',index=False)
    print(summary.round(3).to_string(index=False))
if __name__=='__main__':run(Path(__file__).resolve().parent)
