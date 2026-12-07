"""Three neural clocks, spatial specificity and same-fragment CpG states at Tecr."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
def read(name):return pd.read_table(root/name)
def plot():
    stages=[f'E{d}.5' for d in range(10,17)]
    tissues=['hindbrain','midbrain','forebrain'];colors=['#2d6d77','#71638c','#ab562f']
    tx=pd.concat([read('trajectory_tecr_transcripts.tsv'),read('trajectory_tecr_midbrain_transcripts.tsv')])
    tx['stage']=tx.source.str.split('/').str[1]
    tx['stable']=tx.transcript_id.str.split('.').str[0]
    p=tx.pivot(index=['tissue','stage','file'],columns='stable',values='TPM')
    balance=(100*(p['ENSMUST00000165740']-p['ENSMUST00000019382'])/p.sum(axis=1)).rename('value').reset_index()
    calls=read('trajectory_tecr_region_calls.tsv.gz')
    site=calls[calls.pos0==83622279].rename(columns={'meth':'value'})
    fig,axes=plt.subplots(3,2,figsize=(7.1,7.2),layout='constrained')
    a,b,c,d,e,f=axes.flat
    for ax,frame in [(a,balance),(b,site)]:
        for i,(t,col) in enumerate(zip(tissues,colors)):
            g=frame[frame.tissue==t]
            mean=g.groupby('stage').value.mean().reindex(stages)
            x=np.arange(7)+(i-1)*.075
            for j,st in enumerate(stages):
                y=g.loc[g.stage==st,'value']
                ax.scatter(x[j]+np.linspace(-.025,.025,len(y)),y,color=col,s=8,alpha=.55)
            ax.plot(x,mean,color=col,lw=1.1,label=t.capitalize())
            k=i+2
            ax.plot(x[k-1:k+1],mean.iloc[k-1:k+1],color=col,lw=3)
        ax.set_xticks(range(7),stages,rotation=35)
    a.axhline(0,color='.55',ls=':',lw=.8);a.set_ylabel('Skipping minus inclusion leader\n(% of gene TPM)')
    b.set_ylabel('Protected calls (%)');b.set_ylim(0,100);b.legend(frameon=False,fontsize=6,ncol=1)
    sr=read('trajectory_tecr_three_tissue_sites.tsv')
    c.scatter((sr.pos0-83622279)/1000,sr.all_loss_min,s=5,color='#a3a9aa',alpha=.6,linewidths=0)
    z=sr[sr.all_three];c.scatter((z.pos0-83622279)/1000,z.all_loss_min,s=15,color='#33717b',label='All three dates')
    z=z[z.pos0==83622279];c.scatter([0],z.all_loss_min,s=35,marker='D',color='#b15b31',label='Nominated')
    c.axhline(0,color='.6',lw=.7);c.set(xlabel='Position from nominated CpG (kb)',ylabel='Smallest switch-date loss\nacross three tissues (pp)')
    c.legend(frameon=False,fontsize=6,loc='lower right')
    win=read('trajectory_tecr_region_windows.tsv')
    scores=read('trajectory_tecr_region_scores.tsv').set_index('pos0')
    for t,col in [('hindbrain',colors[0]),('forebrain',colors[2])]:
        v=win[win.tissue==t]
        d.plot(range(1,1+len(v)),v.loss,'o-',ms=3,color=col,lw=1)
        d.plot(0,scores.at[83622279,t+'_loss'],'D',color=col,ms=4)
    d.set_xticks(range(8),['Site','0.1','0.25','0.5','1','2.5','5','10'],rotation=35)
    d.axhline(0,color='.6',lw=.7);d.set(xlabel='Neighbor window radius (kb)',ylabel='Switch-date loss (pp)')
    state=read('trajectory_tecr_pair_changes.tsv').query('neighbor==83622271').set_index('tissue')
    model=read('trajectory_tecr_pair_independence.tsv').query('neighbor==83622271').set_index('tissue')
    for i,(t,col) in enumerate(zip(tissues,colors)):
        e.bar(np.arange(4)+(i-1)*.23,state.loc[t,['p00','p01','p10','p11']],width=.22,color=col)
        row=model.loc[t]
        f.plot([0,1],[row.independent_change,row.obs_change],marker='o',ms=4,lw=1.2,color=col)
    e.axhline(0,color='.6',lw=.7);e.set(xticks=range(4),xticklabels=['00','01','10','11'],xlabel='Neighbor / nominated CpG state',ylabel='Change in fragments (pp)')
    f.set(xlim=(-.25,1.25),xticks=[0,1],xticklabels=['Independent calls','Observed fragments'],ylabel='Increase in state 00 (pp)',ylim=(0,40))
    for ax,title in zip(axes.flat,['a   Leading transcript estimates','b   Nominated upstream CpG','c   Dyads across the Tecr interval','d   Signal after excluding the focal site','e   Same-fragment state changes','f   Expected and observed double loss of protection']):
        ax.set_title(title,loc='left',size=8,weight='bold')
        ax.spines[['right','top']].set_visible(False);ax.tick_params(labelsize=7)
        ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_tecr_local_pattern_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':plot()
