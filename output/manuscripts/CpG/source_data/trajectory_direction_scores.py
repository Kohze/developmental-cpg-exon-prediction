"""Score frozen directional forecasts against a second RNA study, balancing rising and falling events."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
KEY=['gene','event','fid','tissue','step']
HIER=['gene','event','tissue','step']
PRED=['local','distant','rna']

def reduce_genes(d,models):
    score=d.groupby(HIER+['direction'])[models].mean().reset_index()
    for groups in [['gene','event','tissue','direction'],['gene','event','direction'],['gene','direction']]:
        score=score.groupby(groups)[models].mean().reset_index()
    return score

def summarize(d,label,models=PRED):
    genes=reduce_genes(d,models)
    genes['subset']=label
    wide=genes.pivot(index='gene',columns='direction',values=models)
    scores=np.stack([wide[col][[-1,1]].to_numpy() for col in models],axis=-1)
    rng=np.random.default_rng(62534)
    sample=rng.integers(len(wide),size=(5000,len(wide)))
    draws=np.nanmean(scores[sample],axis=1).mean(axis=1)
    assert np.isfinite(draws).all()
    point=np.nanmean(scores,axis=0)
    intervals=d.drop_duplicates(HIER)
    rows=[]
    for j,key in enumerate(models):
        lo,hi=np.quantile(draws[:,j],[.025,.975])
        rows.append(dict(subset=label,measure=key,genes=len(wide),decreasing=int((intervals.direction<0).sum()),increasing=int((intervals.direction>0).sum()),score=point[:,j].mean(),lo=lo,hi=hi,decrease_accuracy=point[0,j],increase_accuracy=point[1,j]))
    pairs=[(0,j) for j in range(1,len(models))] if models==PRED else [(1,0),(2,0),(1,2),(3,0)]
    for i,j in pairs:
        ci=np.quantile(draws[:,i]-draws[:,j],[.025,.975])
        rows.append(dict(subset=label,measure=models[i]+'_minus_'+models[j],genes=len(wide),decreasing=int((intervals.direction<0).sum()),increasing=int((intervals.direction>0).sum()),score=(point[:,i]-point[:,j]).mean(),lo=ci[0],hi=ci[1]))
    return rows,genes

def main():
    enc=pd.read_table(ROOT/'trajectory_predictions.tsv.gz')
    ext=pd.read_table(ROOT/'external_trajectory_predictions.tsv.gz')
    d=enc.merge(ext,on=KEY,suffixes=('_enc','_ext'),validate='one_to_one')
    assert np.allclose(d.local_pred_enc,d.local_pred_ext) and np.allclose(d.control_pred_enc,d.control_pred_ext)
    d=d[d.observed_ext.abs()>1e-8].copy()
    d['direction']=np.sign(d.observed_ext).astype(int)
    for col,source in zip(PRED,['local_pred_enc','control_pred_enc','observed_enc']):
        sign=np.where(d[source].abs()>1e-8,np.sign(d[source]),0)
        d[col]=np.where(sign==0,.5,sign==d.direction).astype(float)
    strong=d[d.strong_enc]
    rows=[];genes=[]
    for name,v in [('all',d),('ENCODE strong',strong),('strong prenatal',strong[strong.step<6]),('strong unflagged',strong[~strong.flagged_enc&~strong.flagged_ext]),('external magnitude >=5',d[d.observed_ext.abs()>=5]),('strong, opposite RNA and local',strong[(strong.local+strong.rna==1)&(strong.local!=.5)])]:
        r,g=summarize(v,name);rows.extend(r);genes.append(g)
    # ENCODE peers exclude both the target and the CpG discovery tissue.
    peer=pd.read_table(ROOT/'peer_clock_predictions.tsv.gz')
    names=['peer','local_shrunk','control_shrunk','rna']
    matched=d.merge(peer[KEY+names[:3]],on=KEY,validate='one_to_one')
    for col in names[:3]:
        sign=np.where(matched[col].abs()>1e-8,np.sign(matched[col]),0)
        matched[col]=np.where(sign==0,.5,sign==matched.direction)
    for name,v in [('peer all',matched),('peer ENCODE strong',matched[matched.strong_enc])]:
        r,g=summarize(v,name,names);rows.extend(r);genes.append(g)
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'trajectory_direction_scores.tsv',sep='\t',index=False)
    pd.concat(genes).to_csv(ROOT/'trajectory_direction_genes.tsv',sep='\t',index=False)
    print(out[out.subset.isin(['all','ENCODE strong','strong, opposite RNA and local'])].round(3).to_string(index=False))
if __name__=='__main__':main()
