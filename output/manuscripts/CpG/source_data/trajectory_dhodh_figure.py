from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent
def run():
    dna=pd.read_table(R/'trajectory_dhodh_heart_methylation.tsv')
    all_dna=pd.read_table(R/'dhodh_encode_exonic_cpgs.tsv' if R.name=='source_data' else R.parent/'dhodh_encode_exonic_cpgs.tsv')
    rna=pd.read_table(R/'trajectory_dhodh_heart_rna.tsv');stages=[f'E{n}.5' for n in range(10,17)]+['P0']
    fig,ax=plt.subplots(2,2,figsize=(7.1,5.6),layout='constrained')
    ax=ax.ravel()
    sites=sorted(dna.pos0.unique(),reverse=True)
    s=ax[0];m=dna.groupby(['pos0','stage']).pct.mean().unstack().loc[sites,stages]
    im=s.imshow(m,aspect='auto',vmin=0,vmax=100,cmap='viridis')
    s.set(yticks=range(6),yticklabels=[str(n-109596000) for n in sites],xticks=range(8),xticklabels=[f'{n}.5' for n in range(10,17)]+['P0'],ylabel='CpG offset from chr8:109,596,000',xlabel='Stage');s.tick_params(axis='x',rotation=60)
    c=fig.colorbar(im,ax=s,orientation='horizontal',shrink=.75,pad=.03);c.set_label('Protected calls (%)',size=7)
    s=ax[1];q=all_dna[all_dna.stage=='postnatal 0 days']
    for tissue,color,style in [('forebrain','#a76e53','--'),('midbrain','#557da1',':'),('hindbrain','#6c6388','-.'),('heart','#147579','-')]:
        v=q[q.tissue==tissue].groupby('mm10_C').pct.mean().reindex(sites)
        s.plot(range(6),v,style,marker='o',ms=2.5,lw=1.1,color=color,label=tissue.capitalize())
    s.set(xticks=range(6),xticklabels=[str(n-109596000) for n in sites],xlabel='CpG offset in transcript order',ylabel='Protected calls (%)',ylim=(-3,104))
    s.tick_params(axis='x',rotation=45);s.legend(frameon=False,fontsize=5.5)
    s=ax[2];q=rna[rna.stage=='P0'].sort_values(['assay','biosample'])
    for j,r in enumerate(q.itertuples()):
        s.plot([r.left_psi,r.right_psi],[j,j],color='.65',lw=1)
        s.plot(r.left_psi,j,'o',mfc='white',mec='#147579',ms=4,label='Left' if j==0 else None)
        s.plot(r.right_psi,j,'|',color='#a45232',ms=8,label='Right' if j==0 else None)
        s.text(42,j,str(r.skipping),ha='center',va='center',size=7)
    s.set(yticks=range(4),yticklabels=['Poly(A) 1','Poly(A) 2','Total 1','Total 2'],xlabel='Junction inclusion (%)',xlim=(35,104),ylim=(-.6,3.8))
    s.text(42,3.48,'Skips',size=6,ha='center');s.legend(loc='lower center',frameon=False,fontsize=6,ncol=2)
    # Show each accession separately. A zero skip still has a finite detection limit.
    data_dir=R if R.name=='source_data' else R.parent
    independent=pd.read_table(data_dir/'dhodh_independent_heart_junctions.tsv')
    by_id=independent.set_index('sample_acc')
    samples=['SRS476317','SRS476316','SRS476315','SRS476314','SRS476313','SRS476325','SRS476324','SRS476320']
    labels=['Ventricle  E17','P1','P10','P28','P90','Cardiomyocytes  P1','P1-2','Fibroblasts  P1-3']
    s=ax[3]
    for j,key in enumerate(samples):
        row=by_id.loc[key]
        assert row.skipping==0
        # Exact one-sided 95% upper limit with zero skips, separately for each denominator.
        for n,offset,color,marker in [(row.left_inclusion,-.13,'#147579','o'),(row.right_inclusion,.13,'#a45232','|')]:
            upper=100*(1-.05**(1/n))
            s.plot([0,upper],[j+offset]*2,color=color,lw=1)
            s.plot(upper,j+offset,marker,color=color,ms=3.5)
    s.set(yticks=range(8),yticklabels=labels,xlabel='Upper bound on skipping (%)',xlim=(-.5,26),ylim=(7.6,-.6))
    s.axhline(4.5,color='.85',lw=.6)
    for s,ttl in zip(ax,['(a)   Heart development','(b)   Tissue means at birth','(c)   P0 heart RNA','(d)   Independent cardiac RNA']):
        s.set_title(ttl,loc='left',size=9,weight='bold');s.tick_params(labelsize=6);s.spines[['top','right']].set_visible(False)
    for ext in ['pdf','svg']:fig.savefig(R/f'trajectory_dhodh_supplement.{ext}',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)
if __name__=='__main__':
    with plt.rc_context({'font.size':7,'pdf.fonttype':42,'svg.fonttype':'none'}):run()
