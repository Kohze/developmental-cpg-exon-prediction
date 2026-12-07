"""Compare the neural RNA-exchange dates to abundance changes of all neighboring genes."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def run():
    ge=pd.read_table(root/'trajectory_tecr_nearby_genes.tsv')
    names=ge.set_index(ge.gene_id.str.split('.').str[0]).gene
    stages=[f'E{d}.5' for d in range(10,17)]
    dates={'forebrain':4,'midbrain':3,'hindbrain':2}
    starts=pd.read_table(root/'trajectory_tecr_model_starts.tsv')
    outside=set(starts.query("gene=='Tecr' and tss0==83607970").tx)
    e=pd.read_table(root/'trajectory_neighborhood_encode.tsv.gz')
    print('Outermost transcript(s)',outside)
    te=e[e.gene_id.str.startswith('ENSMUSG00000031708.')].copy()
    te['outer']=te.TPM.where(te.transcript_id.isin(outside),0.)
    so=te.groupby(['sample','tissue','stage'])[['TPM','outer']].sum().reset_index()
    so['percent']=100*so.outer/so.TPM
    so.to_csv(root/'trajectory_tecr_outer_start_tpm.tsv',sep='\t',index=False)
    print('outer share range',so.percent.min(),so.percent.max())
    summary=[];contrasts=[]
    for label in ['encode','external']:
        tx=pd.read_table(root/f'trajectory_neighborhood_{label}.tsv.gz')
        tx['gene']=tx.gene_id.str.split('.').str[0].map(names)
        assert not tx.gene.isna().any() and not tx.duplicated(['sample','transcript_id']).any()
        v=tx.groupby(['tissue','stage','sample','gene']).TPM.sum().reset_index()
        summary.append(v.assign(series=label))
        for (tissue,gene),g in v.groupby(['tissue','gene']):
            means=g.groupby('stage').TPM.mean().reindex(stages)
            if (means<1).any():continue
            log2fc=np.diff(np.log2(means))
            for i,fold in enumerate(log2fc,1):
                contrasts.append(dict(series=label,tissue=tissue,gene=gene,before=stages[i-1],after=stages[i],log2fc=fold,
                                 baseline=means.iloc[i-1],endpoint=means.iloc[i],focal=i==dates[tissue],
                                 largest_gain=fold>0 and fold==log2fc.max(),largest_loss=fold<0 and fold==log2fc.min()))
    z=pd.DataFrame(contrasts);z.to_csv(root/'trajectory_neighborhood_contrasts.tsv',sep='\t',index=False)
    pd.concat(summary).to_csv(root/'trajectory_neighborhood_specimens.tsv',sep='\t',index=False)
    print(z[z.focal].pivot(index=['series','gene'],columns='tissue',values='log2fc').round(3))
    print(z[z.focal].groupby(['series','gene'])[['largest_gain','largest_loss']].sum().to_string())
if __name__=='__main__':run()
