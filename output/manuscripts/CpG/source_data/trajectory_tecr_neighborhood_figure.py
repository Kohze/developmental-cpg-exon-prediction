"""Main locus figure linking developmental trajectories to the annotated coding exchange."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def plot(root,output):
    read=lambda name:pd.read_table(root/name)
    colors=['#267580','#72608c','#ab562f']
    tissues=['hindbrain','midbrain','forebrain'];days=[2,3,4];stages=[f'E{d}.5' for d in range(10,17)]
    fig=plt.figure(figsize=(7.1,7.2),layout='constrained')
    axes=fig.subplot_mosaic([['a','a'],['b','c'],['d','e'],['f','f']],gridspec_kw={'height_ratios':[1.06,1.15,1.15,.62]})
    a,b,c,d,e,f=[axes[k] for k in 'abcdef']
    profile=read('trajectory_tecr_histone_profile.tsv.gz')
    off=83571000
    for mark,col in [('H3K4me3','#47738d'),('H3K27ac','#aa7542')]:
        v=profile[(profile.mark==mark)&(profile.feature=='profile')].groupby('start').signal.median()
        a.plot((v.index+125-off)/1000,v,color=col,lw=.9,label=mark)
    for position,label,y in [(83573432,'Cassette',.91),(83594480,'Leader starts',.91),(83608081,'Outer starts',.91),(83622279,'CpG',.91)]:
        x=(position-off)/1000;a.axvline(x,color='.6',lw=.7,ls=':')
        a.text(x-.45 if label=='CpG' else x+.38,y,label,ha='right' if label=='CpG' else 'left',transform=a.get_xaxis_transform(),fontsize=6)
    a.set(xlim=(0,53),ylim=(0,a.get_ylim()[1]*1.18),xlabel='Position from mm10 chr8:83,571,000 (kb)',ylabel='ChIP fold enrichment')
    a.legend(frameon=False,ncol=2,fontsize=6,loc='center left')
    tx=pd.concat([read('trajectory_tecr_transcripts.tsv'),read('trajectory_tecr_midbrain_transcripts.tsv')])
    tx['stage']=tx.source.str.split('/').str[1]
    tx['stable']=tx.transcript_id.str.split('.').str[0]
    ext=read('trajectory_exchange_external_tpm.tsv').query("gene=='ENSMUSG00000031708'").rename(columns={'gsm':'file','transcript':'stable','tpm':'TPM'})
    for label,table,ls in [('ENCODE',tx,'-'),('GSE100685',ext,'--')]:
        p=table.pivot(index=['tissue','stage','file'],columns='stable',values='TPM')
        score=(100*(p['ENSMUST00000165740']-p['ENSMUST00000019382'])/p.sum(axis=1)).groupby(['tissue','stage']).mean()
        for t,col in zip(tissues,colors):b.plot(range(7),score[t].reindex(stages),color=col,ls=ls,lw=1.3)
    b.axhline(0,color='.55',lw=.7,ls=':')
    b.legend(handles=[Line2D([],[],ls=ls,color='.3',label=l) for l,ls in [('ENCODE','-'),('GSE100685','--')]],frameon=False,fontsize=6)
    b.set_ylabel('Skipping minus inclusion\n(% of gene TPM)')
    methyl=read('trajectory_tecr_region_calls.tsv.gz').query('pos0==83622279')
    hist=profile.query("feature=='CpG' and mark=='H3K4me3'").copy()
    hist['stage']='E'+hist.age.astype(str)
    for ax,frame,field in [(c,methyl,'meth'),(d,hist,'signal')]:
        for tissue,col,k in zip(tissues,colors,days):
            temp=frame[frame.tissue==tissue]
            mean=temp.groupby('stage')[field].mean().reindex(stages)
            for i,st in enumerate(stages):
                vals=temp.loc[temp.stage==st,field]
                ax.scatter(i+np.linspace(-.045,.045,len(vals)),vals,color=col,s=6,alpha=.52,lw=0)
            ax.plot(range(7),mean,color=col,lw=1,label=tissue.capitalize())
            ax.plot([k-1,k],mean.iloc[k-1:k+1],color=col,lw=3)
    c.legend(frameon=False,fontsize=6);c.set(ylabel='Protected CpG calls (%)',ylim=(0,100))
    d.set(ylabel='H3K4me3 fold enrichment',ylim=(0,21))
    for ax in [b,c,d]:ax.set_xticks(range(7),stages,rotation=35)
    changes=read('trajectory_neighborhood_contrasts.tsv').query("focal and gene in ['Tecr','Dnajb1','Gipc1']")
    for i,gene in enumerate(['Tecr','Dnajb1','Gipc1']):
        for j,(t,col) in enumerate(zip(tissues,colors)):
            y=i+(j-1)*.18
            vals=changes[(changes.gene==gene)&(changes.tissue==t)].set_index('series').log2fc
            e.plot([vals.encode,vals.external],[y,y],color=col,lw=1)
            e.scatter(vals.encode,y,color=col,s=12);e.scatter(vals.external,y,edgecolors=col,facecolors='white',s=14)
    e.axvline(0,color='.55',lw=.7,ls=':');e.set(yticks=range(3),yticklabels=['Tecr','Dnajb1','Gipc1'],ylim=(2.6,-.6),xlabel='Gene TPM change at exchange (log2 fold)')
    f.axis('off')
    models=read('trajectory_tecr_published_proteins.tsv').set_index('tx')
    inc,skip=[models.at[t,'protein'] for t in ['ENSMUST00000019382.16','ENSMUST00000165740.8']]
    prefix=next(i for i,(x,y) in enumerate(zip(inc,skip)) if x!=y)
    suffix=next(i for i,(x,y) in enumerate(zip(inc[::-1],skip[::-1])) if x!=y)
    for y,lab,seq in [(.65,'Inclusion',inc),(.18,'Skipping',skip)]:
        f.text(.01,y,f'{lab} ({len(seq)} aa)',transform=f.transAxes,fontsize=8)
        f.text(.25,y,seq[prefix-6:prefix],family='monospace',fontsize=9,transform=f.transAxes)
        f.text(.43,y,seq[prefix:-suffix],family='monospace',color='#9a4828',fontsize=9,transform=f.transAxes)
        f.text(.80,y,seq[-suffix:-suffix+6],family='monospace',fontsize=9,transform=f.transAxes)
    for ax,head in zip([a,b,c,d,e,f],['a   Chromatin across the locus','b   Exchange of the leading transcripts','c   Protection at the upstream dyad','d   Chromatin around the dyad','e   Total RNA in the neighborhood','f   Predicted protein sequence across the splice junction']):
        ax.set_title(head,loc='left',size=9,weight='bold',pad=5)
        ax.spines[['right','top']].set_visible(False);ax.tick_params(labelsize=7)
        ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    for suffix in ['pdf','svg']:fig.savefig(output/f'figure_15.{suffix}',bbox_inches='tight',pad_inches=.1)
    plt.close(fig)
