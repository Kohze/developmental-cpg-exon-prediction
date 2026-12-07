"""Evaluate changes in a two-CpG interaction against additive and distant models across tissues."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
STAGES=[f'E{x}.5' for x in range(10,17)]+['P0']
PENALTIES=[0.01,0.1,1.,10.,np.inf]

def design(meth,ids):
    left,right=ids
    wide=meth[meth.fid.isin(ids)].pivot(index=['tissue','stage','biosample'],columns='fid',values='mean').reindex(columns=list(ids)).dropna()
    wide.columns=['A','B']
    # The deposited oriented percentages map to deviations from one half.
    # Reversing the orientation only negates that column and its product.
    wide=wide/100-.5
    wide['specimen']=wide.A*wide.B
    group=wide.groupby(['tissue','stage'])
    stages=group.mean()[group.size()==2].reset_index()
    stages['product']=stages.A*stages.B
    stages['step']=stages.stage.map(STAGES.index)
    cols=['A','B','product','specimen']
    stages=stages[['tissue','step',*cols]]
    next_stage=stages.copy();next_stage.step-=1
    d=stages.merge(next_stage,on=['tissue','step'],suffixes=('_start','_end'),validate='one_to_one')
    for col in cols:d[col]=d[col+'_end']-d[col+'_start']
    return d

def fit(x,y,w,alpha):
    if np.isinf(alpha):return np.zeros(x.shape[1])
    w=w/w.sum();scale=np.sqrt(w@(x*x));scale[scale<1e-10]=1
    u=x/scale
    return np.linalg.solve((u.T*w)@u+alpha*np.eye(x.shape[1]),u.T@(w*y))/scale

def weights(d):
    return 1/d.groupby('tissue').step.transform('size').to_numpy()

def evaluate(t,z,cols):
    x=t[cols].to_numpy();y=t.observed.to_numpy()
    errors=np.zeros(len(PENALTIES))
    for tissue in t.tissue.unique():
        held=(t.tissue==tissue).to_numpy();w=weights(t[~held])
        for i,alpha in enumerate(PENALTIES):
            beta=fit(x[~held],y[~held],w,alpha)
            errors[i]+=np.abs(y[held]-np.clip(x[held]@beta,-100,100)).mean()
    # Resolve exact ties in favor of stronger shrinkage.
    chosen=np.flatnonzero(np.isclose(errors,errors.min(),rtol=0,atol=1e-10))[-1]
    alpha=PENALTIES[chosen];beta=fit(x,y,weights(t),alpha)
    return np.clip(z[cols].to_numpy()@beta,-100,100),alpha,beta

def main():
    src=ROOT if ROOT.name=='source_data' else ROOT.parent/'all_switches_dec01'
    early=pd.read_table(src/'daily_frozen_cpg_specimens.tsv.gz');early['stage']='E'+early.age.astype(str)
    later=pd.read_table(ROOT/'later_methylation.tsv.gz');later['stage']=later.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
    meth=pd.concat([early,later]);meth=meth[meth.stage.isin(STAGES)]
    enc=pd.read_table(ROOT/'trajectory_predictions.tsv.gz')
    ext=pd.read_table(ROOT/'external_trajectory_predictions.tsv.gz')
    held=set(ext.tissue.unique());mapping=pd.read_table(src/'cpg_discovery_depth_matched_pairs.tsv').set_index('fid')
    folds=pd.read_table(ROOT/'trajectory_single_pair_weights.tsv')
    predictions=[];params=[];sensitivity=[]
    for r in folds.itertuples():
        a,b=r.fid_a,r.fid_b
        key=['tissue','step'];cols=key+['observed']
        def common(frame):
            x=frame[frame.fid==a][cols].merge(frame[frame.fid==b][cols],on=key,validate='one_to_one',suffixes=('','_b'))
            assert np.allclose(x.observed,x.observed_b)
            return x[cols]
        t=common(enc[~enc.tissue.isin(held)]);z=common(ext)
        assert not set(t.tissue)&set(z.tissue)
        result=z.copy()
        for kind,ids in [('local',(a,b)),('distant',(mapping.at[a,'fid_other'],mapping.at[b,'fid_other']))]:
            design_frame=design(meth,ids)
            train=t.merge(design_frame,on=key,validate='one_to_one');test=z.merge(design_frame,on=key,validate='one_to_one')
            assert len(train)==r.train_intervals and len(test)==r.test_intervals
            assert test[key].equals(result[key])
            for name,features in [('additive',['A','B']),('interaction',['A','B','product']),('specimen',['A','B','specimen'])]:
                pred,alpha,beta=evaluate(train,test,features)
                model=kind+'_'+name
                result[model]=pred
                if kind=='local' and name in ['additive','interaction']:
                    for fixed in PENALTIES[:-1]:
                        co=fit(train[features].to_numpy(),train.observed.to_numpy(),weights(train),fixed)
                        values=np.clip(test[features].to_numpy()@co,-100,100)
                        sensitivity.append(test[key].assign(gene=r.gene,event=r.event,a=a,b=b,model=name,penalty=fixed,error=np.abs(values-test.observed.to_numpy())))
                params.append(dict(gene=r.gene,event=r.event,a=a,b=b,model=model,penalty=alpha,coef_a=beta[0],coef_b=beta[1],coef_product=beta[2] if len(beta)==3 else 0))
        predictions.append(result.assign(gene=r.gene,event=r.event,a=a,b=b))
    fixed=pd.concat(sensitivity)
    hierarchy=['penalty','model','gene','event','tissue','step']
    v=fixed.groupby(hierarchy).error.mean()
    for stop in [5,4,3]:v=v.groupby(level=hierarchy[:stop]).mean()
    fixed_genes=v.unstack('model');fixed_genes.to_csv(ROOT/'trajectory_state_interaction_penalties.tsv',sep='\t')
    print(fixed_genes.groupby('penalty').mean().round(3))
    d=pd.concat(predictions);d.to_csv(ROOT/'trajectory_state_interaction_predictions.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(params).to_csv(ROOT/'trajectory_state_interaction_fits.tsv',sep='\t',index=False)
    models=[s for s in d if s.startswith(('local_','distant_'))];rows=[]
    for label,v in [('all',d),('prenatal',d[d.step<6])]:
        v=v.copy()
        for m in models:v[m]=(v[m]-v.observed).abs()
        v['zero']=v.observed.abs()
        by=v.groupby(['gene','event','tissue','step'])[models+['zero']].mean().groupby(['gene','event','tissue']).mean().groupby(['gene','event']).mean().groupby('gene').mean()
        for m in models+['zero']:
            dif=(by.local_interaction-by[m]).to_numpy();rng=np.random.default_rng(62534)
            lo,hi=np.quantile(rng.choice(dif,(5000,len(dif))).mean(axis=1),[.025,.975])
            rows.append(dict(subset=label,comparator=m,genes=len(by),intervals=len(v.drop_duplicates(['event','tissue','step'])),local=by.local_interaction.mean(),other=by[m].mean(),difference=dif.mean(),lo=lo,hi=hi))
    o=pd.DataFrame(rows);o.to_csv(ROOT/'trajectory_state_interaction_scores.tsv',sep='\t',index=False)
    print(o[o.subset=='all'].round(3).to_string(index=False))
    print(d[(d.gene=='Tecr')&d.step.isin([1,2])].groupby('tissue')[['observed','local_additive','local_interaction','local_specimen']].sum().round(2))
if __name__=='__main__':main()
