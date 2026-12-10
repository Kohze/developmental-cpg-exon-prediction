"""Audit calibration dates, tissue support and temporal ordering for the frozen RNA forecasts."""
from pathlib import Path
import numpy as np
import pandas as pd

DATA=Path(__file__).resolve().parents[1]/'source_data'
KEY=['gene','event','pair','step']
MATCH=['gene','event','pair','discovery','fid']

def gene_mean(rows):
    value=rows.groupby(KEY).mean(numeric_only=True)
    for level in (3,2,1):
        value=value.groupby(level=KEY[:level]).mean()
    return value

def score(rows, baseline, reweighted, local):
    out=rows[MATCH+['step']].copy()
    for column, target in [('enc','observed_enc'),('ext','observed_ext')]:
        residual=rows[target]-baseline
        out[column]=abs(rows[target]-reweighted-local)-abs(residual)
    y=rows.observed_ext
    out['local_pp']=(abs(y-baseline-local)-abs(y-baseline)+abs(y-reweighted-local)-abs(y-reweighted))/2
    out['rna_pp']=out.ext-out.local_pp
    return out

def rolling_coefficients(training, targets, den, add_local):
    data=training.sort_values('gene').reset_index(drop=True)
    genes,start=np.unique(data.gene,return_index=True)
    weight=1/data.groupby(KEY).gene.transform('size')
    for k in (3,2,1):
        weight/=data.groupby(KEY[:k])[KEY[k]].transform('nunique')
    assert np.allclose(np.add.reduceat(weight.to_numpy(),start),1)
    step=np.arange(-den,den+1)/den
    grid=sorted(((a,b) for a in step for b in (step if add_local else [0.])),key=lambda w:(w[0]**2+w[1]**2,abs(w[1]),w))
    idx=pd.Index(genes).get_indexer(targets)
    best=np.full(len(targets),np.inf)
    coeff=np.zeros((len(targets),2))
    for piece in range(0,len(grid),256):
        block=np.array(grid[piece:piece+256])
        forecasts=block[:,0,None]*data.prior.to_numpy()+block[:,1,None]*data.local_pred_enc.to_numpy()
        errors=np.add.reduceat(abs(data.observed_enc.to_numpy()-forecasts)*weight.to_numpy(),start,axis=1)
        loss=np.repeat(errors.sum(axis=1)[:,None],len(targets),axis=1)
        loss[:,idx>=0]-=errors[:,idx[idx>=0]]
        for i,ls in enumerate(loss):
            improve=ls<best-1.e-10
            best[improve]=ls[improve]
            coeff[improve]=block[i]
    return pd.DataFrame(coeff,index=targets,columns=['rna','local'])

def main():
    rows=pd.read_table(DATA/'trajectory_prior_rna_rows.tsv.gz')
    dates=pd.read_table(DATA.parent.parent/'source_data/cpg_discovery_depth_matched_pairs.tsv')[['fid','first','last']]
    data=rows.merge(dates,on='fid',how='left',validate='many_to_one')
    assert len(data)==len(rows) and data.notna()[['first','last']].all().all()
    # Input calibration dates are embryonic. P0 is the final target end and is later than every calibration.
    start=10.5+data.step
    end=(start+1).where(data.step!=6,np.inf)
    same=data['first'].eq(start)&data['last'].eq(end)
    disjoint=~(data['first'].eq(start)|data['first'].eq(end)|data['last'].eq(start)|data['last'].eq(end))
    past=data['last']<start-1
    common=data.loc[same,MATCH].drop_duplicates().merge(data.loc[~same,MATCH].drop_duplicates(),on=MATCH)
    supported=pd.MultiIndex.from_frame(data[MATCH]).isin(pd.MultiIndex.from_frame(common))
    masks={'all':np.ones(len(data),bool),'other interval':~same,
           'calibration, shared contexts':same&supported,'other, shared contexts':~same&supported,
           'disjoint target endpoints':disjoint,'calibration before prior RNA':past}
    fits=pd.read_table(DATA/'coefficient_grid_fits.tsv')
    gene_rows=[]; summaries=[];logs=[];paired=[]
    def store(out,label,grid):
        if label.endswith('shared contexts'):
            by=out.groupby(MATCH)[['ext','enc','local_pp','rna_pp']].mean()
            for group in [KEY[:3],KEY[:2],KEY[:1]]:
                by=by.groupby(level=group).mean()
            means=by
        else:
            means=gene_mean(out)
        means['contrasts']=out[KEY].drop_duplicates().groupby('gene').size()
        gene_rows.extend(means.reset_index().assign(subset=label,grid=grid).to_dict('records'))
        delta=means.ext.to_numpy()
        boot=np.random.default_rng(20261208).choice(delta,(10000,len(delta))).mean(1)
        summaries.append([grid,label,len(out),int(means.contrasts.sum()),len(means),delta.mean(),*np.quantile(boot,[.025,.975])])
        return means.ext
    for grid,models in fits.groupby('grid_step'):
        p=models.pivot(index='gene',columns='model',values=['rna_weight','cpg_weight'])
        base=data.prior*data.gene.map(p['rna_weight','prior only'])
        rw=data.prior*data.gene.map(p['rna_weight','prior + local'])
        local=data.local_pred_enc*data.gene.map(p['cpg_weight','prior + local'])
        out=score(data,base,rw,local)
        effects={label:store(out.loc[mask],label,grid) for label,mask in masks.items()}
        diff=effects['other, shared contexts']-effects['calibration, shared contexts']
        assert diff.notna().all()
        boot=np.random.default_rng(20261208).choice(diff,(10000,len(diff))).mean(1)
        paired.append([grid,len(diff),diff.mean(),*np.quantile(boot,[.025,.975])])
        preds=[]
        for step in sorted(data.loc[past,'step'].unique()):
            training=data[past & (data.step<step)]
            testing=data[past & (data.step==step)]
            if training.empty:
                logs.append([grid,step,0,0,len(testing),0])
                continue
            genes=testing.gene.unique()
            den=round(1/grid)
            a=rolling_coefficients(training,genes,den,False)
            b=rolling_coefficients(training,genes,den,True)
            preds.append(score(testing,testing.prior*testing.gene.map(a.rna),testing.prior*testing.gene.map(b.rna),
                               testing.local_pred_enc*testing.gene.map(b.local)))
            logs.append([grid,step,len(training),training.gene.nunique(),len(testing),len(genes)])
        roll=pd.concat(preds)
        store(roll,'rolling, past calibration',grid)
        store(out.loc[roll.index],'frozen, same rolling rows',grid)
    pd.DataFrame(gene_rows).to_csv(DATA/'calibration_audit_genes.tsv',sep='\t',index=False)
    pd.DataFrame(summaries,columns='grid subset rows contrasts genes delta low high'.split()).to_csv(DATA/'calibration_audit_summary.tsv',sep='\t',index=False)
    pd.DataFrame(logs,columns='grid step train_rows train_genes_before_exclusion test_rows scored_genes'.split()).to_csv(DATA/'calibration_audit_training.tsv',sep='\t',index=False)
    pd.DataFrame(paired,columns='grid genes other_minus_calibration_pp low high'.split()).to_csv(DATA/'calibration_audit_paired.tsv',sep='\t',index=False)

if __name__=='__main__':
    main()
