"""Repeat the frozen ENCODE leave-gene-out forecast on two signed coefficient grids."""
from pathlib import Path
import numpy as np
import pandas as pd

def run(folder):
    data=pd.read_table(folder/'trajectory_prior_rna_rows.tsv.gz').sort_values('gene').reset_index(drop=True)
    keys=['gene','event','pair','step']
    weight=1/data.groupby(keys).gene.transform('size')
    for n in (3,2,1):weight=weight/data.groupby(keys[:n])[keys[n]].transform('nunique')
    genes,start=np.unique(data.gene.to_numpy(),return_index=True)
    assert np.allclose(np.add.reduceat(weight.to_numpy(),start),1)
    records=[]
    for divisions in (20,100):
        for model,feature in [('prior only',None),('prior + local','local_pred_enc'),('prior + distant','control_pred_enc')]:
            coeffs=np.arange(-divisions,divisions+1)/divisions
            grid=sorted(((a,b) for a in coeffs for b in (coeffs if feature else [0.])),key=lambda t:(t[0]**2+t[1]**2,abs(t[1]),t))
            grid=np.asarray(grid)
            best=np.full(len(genes),np.inf);chosen=np.zeros((len(genes),2))
            x=data.prior.to_numpy();y=data.observed_enc.to_numpy();f=data[feature].to_numpy() if feature else np.zeros(len(data))
            for offset in range(0,len(grid),256):
                block=grid[offset:offset+256]
                residual=abs(block[:,0,None]*x+block[:,1,None]*f-y)*weight.to_numpy()
                by_gene=np.add.reduceat(residual,start,axis=1)
                train=by_gene.sum(axis=1,keepdims=True)-by_gene
                ix=train.argmin(axis=0)
                val=train[ix,np.arange(len(genes))]
                improve=val<best-1.e-10
                best[improve]=val[improve];chosen[improve]=block[ix[improve]]
            coef=chosen[np.searchsorted(genes,data.gene)]
            error=np.add.reduceat(abs(coef[:,0]*x+coef[:,1]*f-data.observed_ext.to_numpy())*weight.to_numpy(),start)
            records.extend([1/divisions,model,g,*c,e] for g,c,e in zip(genes,chosen,error))
    fits=pd.DataFrame(records,columns=['grid_step','model','gene','rna_weight','cpg_weight','external_mae_pp'])
    original=pd.read_table(folder/'trajectory_prior_rna_weights.tsv').query("training=='observed_enc'").merge(fits[fits.grid_step==.05],on=['gene','model'],validate='one_to_one')
    assert np.allclose(original.heldout_mae,original.external_mae_pp) and np.allclose(original.rna_weight_x,original.rna_weight_y) and np.allclose(original.cpg_weight_x,original.cpg_weight_y)
    rng=np.random.default_rng(20261203)
    draws=rng.integers(len(genes),size=(10000,len(genes)))
    rows=[]
    for step,group in fits.groupby('grid_step'):
        errors=group.pivot(index='gene',columns='model',values='external_mae_pp')
        for model in ['prior + local','prior + distant']:
            diff=(errors[model]-errors['prior only']).to_numpy();lo,hi=np.quantile(diff[draws].mean(axis=1),[.025,.975])
            rows.append([step,model,len(diff),errors['prior only'].mean(),errors[model].mean(),diff.mean(),lo,hi])
    summary=pd.DataFrame(rows,columns=['grid_step','model','genes','baseline_pp','combined_pp','difference_pp','low_pp','high_pp'])
    fits.to_csv(folder/'coefficient_grid_fits.tsv',sep='\t',index=False)
    summary.to_csv(folder/'coefficient_grid_summary.tsv',sep='\t',index=False)
    print(summary.round(4).to_string(index=False))
if __name__=='__main__':
    base=next(p/'output/manuscripts' for p in Path(__file__).resolve().parents if (p/'output/manuscripts').is_dir())
    run(base/'CpG/timing_extension/source_data')
