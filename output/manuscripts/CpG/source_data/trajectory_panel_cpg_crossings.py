"""Forecast frozen RNA levels from discovery-calibrated CpG changes in held-out tissue pairs."""
from pathlib import Path
import numpy as np
import pandas as pd
from trajectory_panel_crossing import day,STAGES
R=Path(__file__).resolve().parent

def run():
    pairs=pd.read_table(R/'trajectory_panel_crossing_pairs.tsv')
    means=pd.read_table(R/'trajectory_panel_crossing_means.tsv').pivot(index=['event','tissue','study'],columns='stage',values='mean').reindex(columns=STAGES)
    dna=pd.read_table(R/'trajectory_predictions.tsv.gz').query('1<=step<=5')
    profiles={}
    for (event,fid,tissue),h in dna.groupby(['event','fid','tissue']):
        h=h.sort_values('step')
        if list(h.step)!=list(range(1,6)):continue
        profiles[event,fid,tissue]={c:np.r_[0,np.cumsum(h[c+'_pred'])] for c in ['local','control']}
    rows=[];curves=[]
    for r in pairs.itertuples():
        fids=dna.loc[dna.event.eq(r.event),'fid'].unique()
        for fid in fids:
            tissues=[r.tissue1,r.tissue2]
            if any((r.event,fid,t) not in profiles for t in tissues):continue
            for study in ['ENCODE','external']:
                for t in tissues:
                    y=means.loc[(r.event,t,study)].values
                    own=profiles[r.event,fid,t]
                    other=profiles[r.event,fid,next(t2 for t2 in tissues if t2!=t)]
                    changes=dict(own)
                    changes['shared_local']=(own['local']+other['local'])/2
                    changes['swapped_local']=other['local']
                    for feature,change in changes.items():
                        pred=np.clip(y[0]+change,0,100)
                        for s,u,v in zip(STAGES,y,pred):
                            curves.append((r.gene,r.event,fid,r.tissue1,r.tissue2,t,study,feature,s,u,v))
                        for rule,cut in [('common',r.target),('half',(y[0]+y[-1])/2)]:
                            obs=day(y,cut,r.direction)
                            forecast=day(pred,cut,r.direction)
                            rows.append(dict(gene=r.gene,event=r.event,fid=fid,tissue1=r.tissue1,tissue2=r.tissue2,tissue=t,study=study,feature=feature,rule=rule,target=cut,observed=obs,forecast=forecast,net_observed=y[-1]-y[0],net_forecast=pred[-1]-pred[0]))
    out=pd.DataFrame(rows)
    out.to_csv(R/'trajectory_panel_cpg_crossings.tsv',sep='\t',index=False)
    curves=pd.DataFrame(curves,columns=['gene','event','fid','tissue1','tissue2','tissue','study','feature','stage','observed','predicted']).drop_duplicates()
    curves.to_csv(R/'trajectory_panel_cpg_curves.tsv',sep='\t',index=False)
    baseline=curves.query("feature=='local' and stage=='E11.5'")[['event','fid','tissue1','tissue2','study','tissue','observed']].rename(columns={'observed':'baseline'})
    matched=out.merge(baseline,validate='many_to_one').merge(pairs[['event','tissue1','tissue2','direction']],validate='many_to_one')
    summary=[]
    for keys,h in matched.sort_values('tissue').groupby(['gene','event','fid','tissue1','tissue2','study','feature','rule']):
        assert len(h)==2
        shift=np.diff(h.observed)[0]
        predicted=np.diff(h.forecast)[0]
        baseline_sign=-np.sign(np.diff(h.baseline)[0])*h.direction.iloc[0]
        summary.append((*keys,shift,predicted,baseline_sign))
    pd.DataFrame(summary,columns=['gene','event','fid','tissue1','tissue2','study','feature','rule','observed_shift','predicted_shift','initial_order']).to_csv(R/'trajectory_panel_cpg_orders.tsv',sep='\t',index=False)
    print(out[out.gene=='Aplp2'].query("study=='external' and rule=='common'")[['tissue1','tissue2','tissue','feature','target','observed','forecast','net_forecast','net_observed']].round(2).to_string(index=False))
    for (study,feature,rule),q in out.groupby(['study','feature','rule']):
        z=q.groupby(['gene','event','fid','tissue1','tissue2'])[['observed','forecast']].count()
        h=z[z.observed==2]
        print(study,feature,rule,len(h),sum(h.forecast==2),h.index.get_level_values('gene').nunique())
if __name__=='__main__':run()
