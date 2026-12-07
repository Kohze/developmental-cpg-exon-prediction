"""Visualize continuous RNA change at Tecr and its locus-wide CpG comparison."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot(root):
    data=pd.read_table(root/'trajectory_tecr_continuous_intervals.tsv')
    scores=pd.read_table(root/'trajectory_tecr_continuous_scores.tsv.gz')
    colors={'hindbrain':'#267580','midbrain':'#72608c','forebrain':'#ab562f'}
    targets={'hindbrain':'E12.5','midbrain':'E13.5','forebrain':'E14.5'}
    fig,axes=plt.subplots(2,2,figsize=(7.1,5.6),layout='constrained',sharex='row',sharey='row')
    for j,series in enumerate(['ENCODE','GSE100685']):
        ax=axes[0,j]
        g=data[data.series.eq(series)]
        for t,col in colors.items():
            z=g[g.tissue.eq(t)]
            ax.scatter(z.cpg_loss,z.balance_change,s=17,color=col,label=t.capitalize())
            a=z[z.ending_stage.eq(targets[t])]
            ax.scatter(a.cpg_loss,a.balance_change,s=68,facecolors='none',edgecolors=col,lw=1.2)
        ax.axhline(0,color='.75',lw=.7,zorder=0)
        ax.axvline(0,color='.75',lw=.7,zorder=0)
        ax.set(xlabel='Loss of CpG protection (points)')
        if j==0:
            ax.legend(fontsize=6,frameon=False)
            ax.set_ylabel('Change in skipping minus inclusion\n(points of gene TPM)')
        ax.set_title('ab'[j]+'   '+series,loc='left',size=10,weight='bold')
        ax=axes[1,j]
        for adj,col in [('raw','#577786'),('tissue and day centered','#a85836')]:
            z=scores[(scores.series==series)&(scores.window=='all')&(scores.subset=='three tissues')&(scores.adjustment==adj)]
            x=np.sort(z.correlation.dropna())
            ax.step(x,100*np.arange(1,len(x)+1)/len(x),color=col,lw=1.2,where='post',label=adj.capitalize())
            val=z.loc[z.pos0.eq(83622279),'correlation'].item()
            ax.scatter(val,100*(x<=val).mean(),s=33,color=col,marker='D')
        ax.set(xlim=(-1,1),ylim=(-3,103),xlabel='Correlation with daily RNA change')
        if j==0:
            ax.legend(frameon=False,fontsize=6)
            ax.set_ylabel('Cumulative fraction of local CpGs (%)')
        ax.set_title('cd'[j]+'   Local CpG comparison',loc='left',size=10,weight='bold')
    for ax in axes.flat:
        ax.tick_params(labelsize=8)
        ax.spines[['right','top']].set_visible(False)
    for ext in ['pdf','svg']:
        fig.savefig(root/f'trajectory_tecr_continuous_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':
    plot(Path(__file__).resolve().parent)
