"""Fit weights for pairs of frozen single-CpG forecasts outside the four external test tissues."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
KEY=['tissue','step']
def combine(train,test,kind):
    x,y=train[kind+'_a'].to_numpy(),train[kind+'_b'].to_numpy()
    truth=train.observed_a.to_numpy()
    w=1/train.groupby('tissue').step.transform('size').to_numpy()
    diff=x-y
    denom=sum(w*diff**2)
    beta=np.clip(sum(w*diff*(truth-y))/denom,0,1) if denom>1e-10 else .5
    best=float(sum(w*(truth-x)**2)<sum(w*(truth-y)**2))
    for label,b in [('fit',beta),('equal',.5),('best',best)]:
        test[kind+'_'+label]=b*test[kind+'_a']+(1-b)*test[kind+'_b']
    # Competing models can also shrink toward zero. Solve the simplex by
    # comparing its three edges and the unconstrained optimum if interior.
    def amplitude(v):
        den=sum(w*v*v)
        return np.clip(sum(w*v*truth)/den,0,1) if den>1e-10 else 0
    def loss(ab):
        return sum(w*(truth-ab[0]*x-ab[1]*y)**2)
    single=min([(amplitude(x),0),(0,amplitude(y))],key=loss)
    options=[single,(beta,1-beta)]
    matrix=np.column_stack([x,y])
    raw=np.linalg.lstsq(matrix*np.sqrt(w[:,None]),truth*np.sqrt(w),rcond=None)[0]
    if min(raw)>=0 and sum(raw)<=1:options.append(raw)
    full=min(options,key=loss)
    for label,weights in [('single_shrunk',single),('pair_shrunk',full)]:
        test[kind+'_'+label]=weights[0]*test[kind+'_a']+weights[1]*test[kind+'_b']
    return beta,best,full

def paired(d,first,second):
    cols=KEY+['observed','local_pred','control_pred','flagged']
    t=d[d.fid==first][cols].merge(d[d.fid==second][cols],on=KEY,suffixes=('_a','_b'),validate='one_to_one')
    assert np.allclose(t.observed_a,t.observed_b)
    return t

def main():
    enc=pd.read_table(ROOT/'trajectory_predictions.tsv.gz').query("feature=='single'")
    ext=pd.read_table(ROOT/'external_trajectory_predictions.tsv.gz').query("feature=='single'")
    held=set(ext.tissue.unique())
    meta=pd.read_table(ROOT/'cpg_discovery_depth_matched_pairs.tsv' if (ROOT/'cpg_discovery_depth_matched_pairs.tsv').exists() else ROOT.parent/'all_switches_dec01/cpg_discovery_depth_matched_pairs.tsv')
    meta=meta.set_index('fid');pred=[];fits=[]
    for event,g in enc.groupby('event'):
        for a,b in combinations(sorted(g.fid.unique()),2):
            assert meta.at[a,'discovery']==meta.at[b,'discovery']
            if str(meta.at[a,'positions'])==str(meta.at[b,'positions']):continue
            t=paired(g[~g.tissue.isin(held)],a,b)
            z=paired(ext[ext.event==event],a,b)
            if t.tissue.nunique()<2 or t.step.nunique()<3 or z.empty:continue
            assert not set(t.tissue)&held and meta.at[a,'discovery'] not in set(t.tissue)|set(z.tissue)
            info=dict(gene=g.gene.iat[0],event=event,fid_a=a,fid_b=b,train_tissues=t.tissue.nunique(),train_intervals=len(t),test_intervals=len(z))
            for kind in ['local_pred','control_pred']:
                weight,best,shrunk=combine(t,z,kind)
                info[kind+'_weight_a']=weight;info[kind+'_best_a']=best;info[kind+'_shrunk_a'],info[kind+'_shrunk_b']=shrunk
            fits.append(info)
            pred.append(z.assign(gene=info['gene'],event=event,fid_a=a,fid_b=b))
    f=pd.DataFrame(fits);d=pd.concat(pred,ignore_index=True);models=[k for k in d if k.endswith(('_fit','_equal','_best','_shrunk'))]
    f.to_csv(ROOT/'trajectory_single_pair_weights.tsv',sep='\t',index=False)
    d.to_csv(ROOT/'trajectory_single_pair_predictions.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    rows=[]
    for subset,g in [('all',d),('prenatal',d[d.step<6]),('unflagged target',d[~(d.flagged_a|d.flagged_b)])]:
        z=g.copy()
        for k in models:z[k]=(z[k]-z.observed_a).abs()
        z['zero']=z.observed_a.abs()
        v=z.groupby(['gene','event','tissue','step'])[models+['zero']].mean().groupby(['gene','event','tissue']).mean().groupby(['gene','event']).mean().groupby('gene').mean()
        for baseline in ['local_pred_fit','local_pred_pair_shrunk']:
            for k in models+['zero']:
                dif=(v[baseline]-v[k]).to_numpy();rng=np.random.default_rng(62534)
                lo,hi=np.quantile(rng.choice(dif,(5000,len(dif))).mean(axis=1),[.025,.975])
                rows.append(dict(subset=subset,baseline=baseline,comparator=k,genes=len(v),intervals=len(z.drop_duplicates(['event','tissue','step'])),local=v[baseline].mean(),other=v[k].mean(),difference=dif.mean(),lo=lo,hi=hi))
    o=pd.DataFrame(rows);o.to_csv(ROOT/'trajectory_single_pair_scores.tsv',sep='\t',index=False)
    print(f[f.gene=='Tecr'].to_string(index=False));print(o[o.subset=='all'].round(2).to_string(index=False));print('Pairs',len(f),'events',f.event.nunique())
if __name__=='__main__':main()
