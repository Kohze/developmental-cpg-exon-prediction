from trajectory_test import HERE,A,STAGES
import numpy as np,pandas as pd
def main():
    d=pd.read_table(HERE/'trajectory_prrc2b_dyads.tsv')
    x=d.pivot(index=['tissue','stage','biosample'],columns='pos0',values='pct').dropna().sort_index(axis=1)
    g=x.groupby(['tissue','stage']);x=g.mean()[g.size()==2]
    targets=pd.read_table(HERE/'external_trajectory_predictions.tsv.gz').query('fid==1270')
    ev=pd.read_table(A/'daily_one_discovery_per_event.tsv')
    tr=ev[ev.event==targets.event.iloc[0]].iloc[0];dy=(tr.left_delta+tr.right_delta)/2
    rows=[]
    for label,sign in [('A,B,C increase',[1,1,1]),('A decreases',[-1,1,1]),('B decreases',[1,-1,1]),('C decreases',[1,1,-1])]:
        v=(x*np.array(sign)).mean(axis=1);den=v.loc[('midbrain','E13.5')]-v.loc[('midbrain','E12.5')]
        for r in targets.itertuples():
            pred=np.clip(dy*(v.loc[(r.tissue,STAGES[r.step+1])]-v.loc[(r.tissue,STAGES[r.step])])/den,-100,100)
            if label=='C decreases':assert abs(pred-r.local_pred)<.001
            rows.append(dict(pattern=label,tissue=r.tissue,step=r.step,discovery_dna_delta=den,pred=pred,observed=r.observed,error=abs(pred-r.observed),zero=r.zero_error))
    a=pd.DataFrame(rows)
    # Condition on target methylomes only. Equalize RMS with equal tissue weight.
    rms=(a.assign(square=a.pred**2).groupby(['pattern','tissue']).square.mean().groupby('pattern').mean())**.5
    a['matched_pred']=a.pred*(rms['C decreases']/a.pattern.map(rms))
    a['matched_error']=(a.matched_pred-a.observed).abs()
    a.to_csv(HERE/'trajectory_prrc2b_orientation.tsv',sep='\t',index=False)
    print(a.groupby(['pattern','tissue'])[['discovery_dna_delta','error','matched_error','zero']].mean().groupby('pattern').mean().round(3))
if __name__=='__main__':main()
