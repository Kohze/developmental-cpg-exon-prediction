"""Render held-out RNA ordering with gene-bootstrap uncertainty."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
data = pd.read_table(root / 'trajectory_tissue_ordering_summary.tsv')
plt.rcParams.update({'font.size': 9, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.65), sharey=True, layout='constrained')
axes[0].set_yticks(range(4), ['All tissue contrasts\n106 genes', 'Local forecast ≥10 pp\n76 genes',
                              'Order of two dates\n100 genes', 'Disjoint intervals\n92 genes'])
for axis, lines, center, title in [
    (axes[0], [('local','Local CpG','#24646b','o'), ('distant','Distant CpG','#a05331','s'),
               ('rna','ENCODE RNA','#585287','^')], 50, 'a   Directional agreement'),
    (axes[1], [('local minus distant','Local − distant','#a05331','s'),
               ('local minus RNA','Local − RNA','#585287','^')], 0, 'b   Paired differences')]:
    axis.axvline(center, color='.6', lw=.8, ls=':')
    for offset, (key, label, color, marker) in enumerate(lines):
        v=data[data.predictor==key]
        y=np.arange(len(v)) + .19*(offset-(len(lines)-1)/2)
        axis.hlines(y, 100*v.lower, 100*v.upper, color=color, lw=1.1)
        axis.scatter(100*v.score,y,color=color,s=19,marker=marker,label=label)
    axis.set_title(title,loc='left',fontweight='bold',fontsize=10)
    axis.legend(loc='upper center', bbox_to_anchor=(.5,-.21),frameon=False,fontsize=8,ncol=2)
    axis.grid(axis='y',linewidth=.45,color='.90')
axes[0].invert_yaxis()
axes[0].set_xlabel('Gene-balanced agreement (%)')
axes[1].set_xlabel('Difference in agreement (pp)')
for ext in ['pdf','svg']:
    fig.savefig(root/f'trajectory_tissue_ordering_figure.{ext}')

