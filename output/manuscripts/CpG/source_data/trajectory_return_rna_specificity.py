"""Score frozen DNA-to-RNA scaling on post-match Tcf12 intervals at the selected site and controls."""
from pathlib import Path
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
def run():
    z=pd.read_table(P/'trajectory_return_preprofile_controls.tsv.gz')
    z=z[z.depth_match&(z.pre_max_error<=5)].copy()
    anchor=(z.chrom=='chr9')&(z.pos0==72156447)
    assert anchor.sum()==1 and len(z)==179
    discovery=pd.read_table(P/'trajectory_tcf12_region_scores.tsv').query('pos0==72156447').iloc[0].training_loss
    sel=pd.read_table(P.parent/'all_switches_dec01/daily_one_discovery_per_event.tsv')
    sel=sel[(sel.gene=='Tcf12')&sel.event.str.contains('71868998')].iloc[0]
    slope=-(sel.left_delta+sel.right_delta)/(2*discovery)
    z['E15.5']=z['E14.5']+z['return']
    pred=slope*np.diff(z[['E14.5','E15.5','E16.5','P0']].to_numpy(),axis=1)
    rows=[]
    for name,prefix in [('external','external_'),('external_canonical','external_'),('ENCODE','')]:
        obs=pd.read_table(P/(prefix+'trajectory_predictions.tsv.gz'))
        obs=obs[(obs.fid==185)&(obs.tissue=='midbrain')&(obs.step>=4)].sort_values('step')
        assert np.allclose(pred[anchor][0],obs.local_pred,atol=.001)
        if name=='external_canonical':
            q=pd.read_table(P/'external_all_stage_counts.tsv.gz')
            q=q[(q.event==sel.event)&(q.tissue=='midbrain')].copy()
            for side in ['left','right']:
                inc=q[side+'_inc'];den=inc+q[side+'_skip']
                q[side]=(100*inc/den).where(den>=20)
            q['psi']=q[['left','right']].mean(axis=1,skipna=False)
            g=q.groupby('stage').psi.agg(['mean','count']).loc[['E14.5','E15.5','E16.5','P0']]
            assert g['count'].eq(2).all()
            obs=obs.copy();obs['observed']=np.diff(g['mean'])
        errs=np.abs(pred-obs.observed.to_numpy())
        for label,metric in [('return',errs[:,0]),('later_two',errs[:,1:].mean(axis=1)),('all_three',errs.mean(axis=1))]:
            target=metric[anchor][0];ctrl=metric[~anchor]
            rows.append(dict(cohort=name,interval=label,slope=slope,focal_mae=target,control_median_mae=np.median(ctrl),controls=len(ctrl),as_good=(ctrl<=target).sum(),zero_mae=(abs(obs.observed.iloc[0]) if label=='return' else abs(obs.observed.iloc[1:]).mean() if label=='later_two' else abs(obs.observed).mean())))
    result=pd.DataFrame(rows);result.to_csv(P/'trajectory_return_rna_specificity.tsv',sep='\t',index=False)
    print(result.round(3).to_string(index=False))
if __name__=='__main__':run()
