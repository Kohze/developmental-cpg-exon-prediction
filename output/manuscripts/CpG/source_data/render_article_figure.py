"""Regenerate a main Article figure from the files accompanying this manuscript.

Run from a copy of the manuscript folder: python source_data/render_article_figure.py 1
The PDF and SVG use the source figure number given in article_figure_sources.html.
"""
from pathlib import Path
import importlib
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
FIGURES={
    'CpG':[(1,'lead_figures','cpg'),(6,'revision_figures','atlas'),(10,'trajectory_elmo2_benchmark_figure','main'),(13,'trajectory_return_figure','plot'),(14,'trajectory_exchange_figure','plot'),(15,'trajectory_tecr_neighborhood_figure','plot')],
    'Dlk1':[(1,'lead_figures','dlk'),(6,'revision_figures','dlk'),(7,'trajectory_clone_figures','clones'),(9,'fetal_terminal_figure','main'),(10,'fetal_postnatal_figure','plot'),(11,'fetal_adrenal_end_figure','plot')],
    'Fn1':[(1,'lead_figures','fn1'),(7,'fn1_screen_figure','main'),(8,'fn1_enah_context_figure','main'),(9,'fn1_all_cassette_grid_figure','main'),(10,'fn1_all_cassette_transfer_figure','plot'),(11,'fn1_all_cassette_signature_figure','plot')]
}
def genotypes():
    data=pd.read_table(HERE.parent/'figure_4_source.tsv')
    fig,axes=plt.subplots(1,2,figsize=(7.1,2.85),layout='constrained')
    for ax,col,label in zip(axes,['FPKM','C2_pct_of_C_pair'],['Dlk1 abundance (FPKM)','C2 share of C + C2 (%)']):
        for j,g in enumerate(['WT','3bKO','3bKI']):
            v=data.loc[data.genotype==g,col].to_numpy();assert len(v)==3
            ax.scatter(j+np.linspace(-.08,.08,len(v)),v,color=['#176b85','#b35e1c','#557648'][j],s=28)
            ax.hlines(np.exp(np.log(v).mean()) if col=='FPKM' else v.mean(),j-.21,j+.21,color='#27343a')
        ax.set(xticks=range(3),xticklabels=['WT','KO','KI'],ylabel=label,ylim=(0,100 if col=='C2_pct_of_C_pair' else data[col].max()*1.1))
        ax.text(-.16,1.04,'ab'[list(axes).index(ax)],transform=ax.transAxes,fontweight='bold',fontsize=12)
    for ext in ['pdf','svg']:fig.savefig(HERE.parent/f'figure_4.{ext}',bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
def render(number):
    paper=next(k for k,probe in [('CpG','lead_elmo2_changes.tsv'),('Dlk1','lead_dlk1_specimens.tsv'),('Fn1','lead_fn1_genotypes.tsv')] if (HERE/probe).exists())
    source,module,func=FIGURES[paper][number-1]
    fn=getattr(importlib.import_module(module),func)
    if source==1:fn(HERE.parent)
    elif func=='genotypes':
        with plt.rc_context({'font.size':9,'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'svg.fonttype':'none'}):fn()
    elif func=='plot':
        with plt.rc_context({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none'}):
            if paper=='Fn1':fn(HERE)
            else:fn(HERE,HERE.parent)
    else:fn()
    return source,module
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('number',type=int,choices=range(1,7))
    render(parser.parse_args().number)
