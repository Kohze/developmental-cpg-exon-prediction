"""RNA abundance, sorted cortical populations and predicted coding differences at Tmem184b."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
def plot(root):
    routes=pd.read_table(root/'trajectory_tmem184b_route_changes.tsv')
    fig,axes=plt.subplots(3,2,figsize=(7.1,7.2),layout='constrained')
    a,b,c,d,e,f=axes.flat
    for ax,series in [(a,'ENCODE'),(b,'GSE100685')]:
        for i,tissue in enumerate(['hindbrain','midbrain','forebrain']):
            for j,(metric,col) in enumerate([('inclusion','#226870'),('skipping','#a54e23')]):
                r=routes[(routes.series==series)&(routes.tissue==tissue)&(routes.metric==metric)].iloc[0]
                y=i+.14*(2*j-1)
                ax.plot([r.smallest,r.largest],[y,y],color=col,lw=1)
                ax.scatter(r.change,y,s=19,color=col,label=metric.capitalize() if i==0 else None)
        ax.axvline(0,color='.45',lw=.8,ls=':')
        ax.set(yticks=range(3),yticklabels=['Hindbrain','Midbrain','Forebrain'],ylim=(2.65,-.65),xlim=(-18,10),xlabel='Change in route TPM at exchange')
    a.legend(frameon=False,fontsize=6,ncol=2,loc='lower left')
    reads=pd.read_table(root/'trajectory_tmem184b_sorted_rna.tsv')
    dna=pd.read_table(root/'trajectory_tmem184b_sorted_dna.tsv.gz').query('pos0==79354783').copy()
    dna['protected']=100*dna.m/(dna.m+dna.u)
    for i,(group,role,col) in enumerate([('progenitor','baseline','#72608c'),('neuron','comparison','#226870')]):
        for ax,values,den in [(c,reads[reads.group==role].usage,reads[reads.group==role][['left_total','right_total']].min(axis=1)),(d,dna[dna.cell==group].protected,(dna[dna.cell==group].m+dna[dna.cell==group].u))]:
            for j,(y,n) in enumerate(zip(values,den)):
                x=i+(j-.5)*.24
                ax.plot(x,y,'o',color=col,ms=5)
                ax.annotate(str(n),(x,y),xytext=(4,0),textcoords='offset points',size=6,va='center')
            ax.hlines(values.mean(),i-.19,i+.19,color=col,lw=1)
    for ax,yl in [(c,'Junction inclusion (%)'),(d,'CpG protection (%)')]:
        ax.set(xticks=[0,1],xticklabels=['Progenitors','Neurons'],ylabel=yl,xlim=(-.48,1.5),ylim=(-4,105))
    ko=pd.read_table(root/'trajectory_elmo2_srrm4_panel_counts.tsv.gz')
    ko=ko[ko.event.isin(['ENSMUSG00000009035.15:79362885-79363657-79363678-79365284','ENSMUSG00000017670.16:165301991-165303665-165303701-165304899'])].copy()
    ko['usage']=sum(50*ko[k+'_inc']/(ko[k+'_inc']+ko[k+'_skip']) for k in ['left','right'])
    for i,gene in enumerate(['Tmem184b','Elmo2']):
        for j,(t,col) in enumerate([('cortex','#226870'),('hippocampus','#a54e23')]):
            v=ko[(ko.gene==gene)&(ko.tissue==t)]
            contrasts=v[v.genotype.eq('KO')].usage.to_numpy()[:,None]-v[v.genotype.eq('Control')].usage.to_numpy()
            y=i+.15*(2*j-1)
            e.plot([contrasts.min(),contrasts.max()],[y,y],color=col,lw=1)
            e.scatter(contrasts.mean(),y,color=col,s=15,label=t.capitalize() if i==0 else None)
    e.axvline(0,color='.45',lw=.8,ls=':')
    e.set(yticks=[0,1],yticklabels=['Tmem184b','Elmo2'],xlabel='Knockout minus control (points)',ylim=(1.74,-.55))
    e.legend(frameon=False,fontsize=6,ncol=2,loc='lower center')
    proteins=pd.read_table(root/'trajectory_tmem184b_coding_models.tsv').query('complete')
    inc=proteins[proteins.cassette].protein.item()
    skips=proteins[~proteins.cassette].protein.unique()
    assert len(skips)==1 and inc[:327]+inc[334:]==skips[0]
    f.axis('off')
    for y,name,insert,seq in [(.65,'Inclusion',inc[327:334],inc),(.25,'Skipping','-------',skips[0])]:
        f.text(0,y+.14,f'{name} ({len(seq)} aa)',transform=f.transAxes,fontsize=8)
        f.text(0,y,inc[320:327]+insert+inc[334:341],transform=f.transAxes,family='monospace',fontsize=9,color='#226870' if name=='Inclusion' else '.3')
    for ax,title in zip(axes.flat,['a   ENCODE RNA pools','b   External RNA pools','c   E15.5 cortical RNA','d   E15.5 cortical WGBS','e   E18.5 Srrm4 loss','f   Predicted protein junction']):
        ax.set_title(title,loc='left',size=9,weight='bold')
        ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=7)
        ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    for ext in ['pdf','svg']:fig.savefig(root/f'trajectory_tmem184b_route_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':plot(Path(__file__).resolve().parent)
