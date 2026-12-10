"""Render the candidate calibration and rolling-validation figure in both vector formats."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]

def main():
    gene=pd.read_table(ROOT/'source_data/calibration_audit_genes.tsv').query('grid==.05')
    total=pd.read_table(ROOT/'source_data/calibration_audit_summary.tsv').query('grid==.05').set_index('subset')
    plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.18,2.85))
    fig.subplots_adjust(left=.085,right=.97,bottom=.22,top=.81,wspace=1.03)
    colors=['#356b84','#aa542d']
    for i,name in enumerate(['Tmem184b','Gnas']):
        s=gene[gene.gene==name].set_index('subset')
        vals=s.loc[['all','calibration, shared contexts','other, shared contexts'],'ext']
        x=np.arange(3)+(i-.5)*.11
        a.scatter(x[0],vals.iloc[0],color=colors[i],marker=['o','s'][i],s=17)
        a.plot(x[1:],vals.iloc[1:],lw=1,color=colors[i],marker=['o','s'][i],ms=4,label=name)
    a.axhline(0,color='.45',lw=.6,ls='--')
    a.set(xticks=[0,1,2],xticklabels=['All','Calibration\ndate','Other\ndates'],ylabel='Change in RNA error (points)',xlim=(-.28,2.3),ylim=(-.87,.52))
    a.legend(frameon=False,fontsize=7.1,loc='lower right',handlelength=1.4)
    a.set_title('a   Candidate gains',loc='left',fontweight='bold',fontsize=10)
    labels=['calibration, shared contexts','other, shared contexts','frozen, same rolling rows','rolling, past calibration']
    short=['Calibration date (66)','Other dates (66)','Frozen weights (77)','Earlier weights (77)']
    for i,(name,loc) in enumerate(zip(labels,[3.4,2.4,.9,-.1])):
        row=total.loc[name]
        b.errorbar(row.delta,loc,xerr=[[row.delta-row.low],[row.high-row.delta]],fmt='o',ms=4,color=colors[i//2],capsize=2,lw=1)
    b.axvline(0,color='.45',lw=.6,ls='--')
    b.set(yticks=[3.4,2.4,.9,-.1],yticklabels=short,ylim=(-.65,4),xlim=(-.22,.39),xlabel='Change in RNA error (points)')
    b.set_title('b   Transfer across genes',loc='left',fontweight='bold',fontsize=10)
    for ax in [a,b]:
        ax.tick_params(labelsize=7.2,length=3)
    for ext in ['pdf','svg']:
        fig.savefig(ROOT/('calibration_transfer.'+ext))
    plt.close(fig)

if __name__=='__main__':
    main()
