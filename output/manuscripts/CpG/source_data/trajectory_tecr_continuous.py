"""Compare Tecr methylation loss with continuous RNA changes across every prenatal interval."""
from pathlib import Path
import numpy as np
import pandas as pd

TISSUES = ['hindbrain','midbrain','forebrain']
STAGES = [f'E{d}.5' for d in range(10,17)]
GENE = 'ENSMUSG00000031708'
SKIP = 'ENSMUST00000165740'
INCLUDE = 'ENSMUST00000019382'
SITE = 83622279

def center(matrix):
    return matrix - matrix.mean(axis=-1,keepdims=True) - matrix.mean(axis=-2,keepdims=True) + matrix.mean(axis=(-2,-1),keepdims=True)

def score(x, y):
    xc = x - x.mean(axis=(-2,-1),keepdims=True)
    yc = y - y.mean()
    den = np.sqrt((xc**2).sum(axis=(-2,-1))*(yc**2).sum())
    return np.divide((xc*yc).sum(axis=(-2,-1)),den,out=np.full(len(x),np.nan),where=den>0)

def run(root):
    calls = pd.read_table(root/'trajectory_tecr_region_calls.tsv.gz')
    full = pd.read_table(root/'trajectory_tecr_three_tissue_sites.tsv').pos0
    grid = pd.MultiIndex.from_product([TISSUES,STAGES],names=['tissue','stage'])
    m = calls[calls.pos0.isin(full)].groupby(['pos0','tissue','stage']).meth.mean().unstack(['tissue','stage']).reindex(index=full,columns=grid)
    assert m.notna().all().all() and len(m)==938
    losses = -np.diff(m.to_numpy().reshape(len(full),3,7),axis=2)
    tx = pd.concat([pd.read_table(root/name) for name in ['trajectory_tecr_transcripts.tsv','trajectory_tecr_midbrain_transcripts.tsv']])
    tx['stage'] = tx.source.str.split('/').str[1]
    tx['transcript'] = tx.transcript_id.str.split('.').str[0]
    ext = pd.read_table(root/'trajectory_exchange_external_tpm.tsv').query('gene==@GENE').rename(columns={'gsm':'file','tpm':'TPM'})
    scores, intervals = [], []
    for series, data in [('ENCODE',tx),('GSE100685',ext)]:
        wide = data[data.tissue.isin(TISSUES)&data.stage.isin(STAGES)].pivot(index=['tissue','stage','file'],columns='transcript',values='TPM')
        assert wide[[SKIP,INCLUDE]].notna().all().all()
        balance = 100*(wide[SKIP]-wide[INCLUDE])/wide.sum(axis=1)
        usage = balance.groupby(['tissue','stage']).mean().reindex(grid).to_numpy().reshape(3,7)
        changes = np.diff(usage,axis=1)
        assert np.isfinite(changes).all()
        for i,tissue in enumerate(TISSUES):
            for j,stage in enumerate(STAGES[1:]):
                intervals.append((series,tissue,stage,changes[i,j],losses[m.index.get_loc(SITE),i,j]))
        for window,start in [('all',0),('E11.5 onward',1)]:
            for subset,ts in [('three tissues',[0,1,2]),('validation tissues',[0,2])]:
                x,y = losses[:,ts,start:],changes[ts,start:]
                for adjustment,xx,yy in [('raw',x,y),('tissue and day centered',center(x),center(y))]:
                    corr=score(xx,yy)
                    scores.append(pd.DataFrame(dict(series=series,window=window,subset=subset,adjustment=adjustment,pos0=m.index,correlation=corr,rank=pd.Series(corr).rank(ascending=False,method='min').to_numpy())))
    tables=pd.concat(scores,ignore_index=True)
    tables.to_csv(root/'trajectory_tecr_continuous_scores.tsv.gz',sep='\t',index=False)
    pd.DataFrame(intervals,columns=['series','tissue','ending_stage','balance_change','cpg_loss']).to_csv(root/'trajectory_tecr_continuous_intervals.tsv',sep='\t',index=False)
    print(tables[tables.pos0.eq(SITE)].round(3).to_string(index=False))
if __name__=='__main__':
    run(Path(__file__).resolve().parent)
