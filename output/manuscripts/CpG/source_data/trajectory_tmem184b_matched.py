"""Compare RNA and CpG protection between accession-matched replicates at fixed tissue and stage."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
BRAIN=['forebrain','hindbrain','midbrain']
def run(root):
    dna=pd.read_table(root/'trajectory_tmem184b_tissue_dna.tsv').query('depth>=5')
    counts=pd.read_table(root/'trajectory_exchange_junction_specimens.tsv.gz')
    event,=pd.read_table(root/'trajectory_exchange_matched_timing.tsv').query("gene=='Tmem184b'").event.unique()
    r=counts[(counts.event==event)&(counts.series=='ENCODE')].copy()
    for side in ['left','right']:
        r[side+'_depth']=r[side+'_inc']+r.skipping
        r[side]=100*r[side+'_inc']/r[side+'_depth']
    r=r[(r.left_depth>=20)&(r.right_depth>=20)]
    r['inclusion']=(r.left+r.right)/2
    p=r.merge(dna,left_on=['specimen','tissue','stage'],right_on=['biosample','tissue','stage'],validate='one_to_one')
    keys=['tissue','stage']
    membership=r.groupby(keys).size().rename('eligible_rna').to_frame().join(
        dna.groupby(keys).size().rename('eligible_dna'),how='outer').join(p.groupby(keys).size().rename('matched'))
    membership.fillna(0).astype(int).to_csv(root/'trajectory_tmem184b_matched_coverage.tsv',sep='\t')
    rows=[]
    for (tissue,stage),g in p.groupby(keys):
        if len(g)!=2:continue
        lo,hi=g.sort_values(['protection','biosample']).itertuples()
        rows.append(dict(tissue=tissue,stage=stage,lower=lo.biosample,higher=hi.biosample,
                         lower_dna_depth=lo.depth,higher_dna_depth=hi.depth,
                         protection=hi.protection-lo.protection,inclusion=hi.inclusion-lo.inclusion,
                         left=hi.left-lo.left,right=hi.right-lo.right))
    d=pd.DataFrame(rows)
    d.to_csv(root/'trajectory_tmem184b_matched_pairs.tsv',sep='\t',index=False)
    reports=[]
    for label,subset in [('all',d),('brain',d[d.tissue.isin(BRAIN)]),('other',d[~d.tissue.isin(BRAIN)])]:
        for floor in [5,10,20]:
            g=subset[(subset.lower_dna_depth>=floor)&(subset.higher_dna_depth>=floor)]
            for side in ['inclusion','left','right']:
                use=g[(g.protection>1e-8)&(g[side].abs()>1e-8)]
                if use.empty:continue
                same=int((use[side]>0).sum());interval=binomtest(same,len(use)).proportion_ci()
                reports.append(dict(subset=label,depth=floor,measure=side,total=len(g),nontied=len(use),same=same,
                                    lower=interval.low,upper=interval.high,median_diff=g[side].median()))
    z=pd.DataFrame(reports);z.to_csv(root/'trajectory_tmem184b_matched_summary.tsv',sep='\t',index=False)
    print(z[z.measure=='inclusion'].round(3).to_string(index=False))
    fig=plt.figure(figsize=(7.1,5.2),layout='constrained')
    grid=fig.add_gridspec(2,2,height_ratios=[1.25,1])
    a,b,c=fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])
    for subset,color,marker,label in [(~d.tissue.isin(BRAIN),'#929292','o','Other tissues'),(d.tissue.isin(BRAIN),'#186f74','s','Three brain regions')]:
        g=d[subset];a.scatter(g.protection,g.inclusion,s=19,color=color,marker=marker,alpha=.8,label=label)
    a.axhline(0,color='.45',lw=.8,ls=':')
    a.set(xlabel='Within-pair protection difference (points)',ylabel='Inclusion in higher minus lower\nprotection specimen (points)')
    a.legend(frameon=False,fontsize=7)
    for j,key in enumerate(['brain','other']):
        g=z[(z.measure=='inclusion')&(z.depth==5)&(z.subset==key)].iloc[0]
        x=g.same/g.nontied
        b.errorbar(x,j,xerr=[[x-g.lower],[g.upper-x]],fmt='o',ms=5,color='#186f74' if j==0 else '#555555',capsize=3)
        b.text(x,j+.14,f'{int(g.same)}/{int(g.nontied)}',ha='center',size=8)
    b.axvline(.5,color='.45',lw=.8,ls=':')
    b.set(xlim=(0,1),ylim=(-.45,1.5),yticks=[0,1],yticklabels=['Brain','Other'],xlabel='Fraction with higher inclusion')
    for ax,t in [(a,'a   Matched specimen contrasts'),(b,'b   Agreement within tissue and stage')]:
        ax.set_title(t,loc='left',size=9,weight='bold');ax.tick_params(labelsize=8)
        ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8);ax.spines[['top','right']].set_visible(False)
    bridge=pd.read_table(root/'trajectory_e145_strain_contrasts.tsv')
    features=[('Tmem184b','forebrain'),('Tecr','forebrain'),('Tmem184b','limb')]
    for j,(end,color,marker,label) in enumerate([('E14.5','#aa582e','s','E13.5 to E14.5'),('E15.5','#186f74','o','E13.5 to E15.5')]):
        for i,(locus,tissue) in enumerate(features):
            r=bridge.query('locus==@locus and tissue==@tissue and start=="E13.5" and end==@end').iloc[0]
            y=i+(j-.5)*.25
            c.hlines(y,r.minimum,r.maximum,color=color,lw=1)
            c.plot(r.change,y,marker,color=color,ms=4,label=label if i==0 else None)
    c.axvline(0,color='.45',lw=.8,ls=':')
    c.set(yticks=range(3),yticklabels=[f'{l} / {t}' for l,t in features],ylim=(2.65,-.55),xlabel='Change in CpG protection (percentage points)')
    c.legend(frameon=False,fontsize=7,loc='lower left',ncol=2)
    c.set_title('c   Omitting the E14.5 methylomes',loc='left',size=9,weight='bold')
    c.spines[['top','right']].set_visible(False);c.tick_params(labelsize=8);c.xaxis.label.set_size(8)
    for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_tmem184b_matched_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':run(ROOT)
