"""Display crossing times and focal CpG protection at matched RNA inclusion levels."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

root = Path(__file__).resolve().parent
data = pd.read_table(root / 'trajectory_dync1i2_crossings.tsv')
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'pdf.fonttype': 42, 'svg.fonttype': 'none'})
fig, axes = plt.subplots(3, 2, figsize=(7.1, 7.6), layout='constrained', sharey='row')
for col, series in enumerate(['ENCODE','GSE100685']):
    for row, variable in enumerate(['day','protection']):
        ax = axes[row,col]
        ax.axvline(50, lw=.7, color='.6', ls=':')
        for tissue,color,style in [('forebrain','#a44821','-'),('hindbrain','#236967','--'),('midbrain','#564985','-.')]:
            panel = data[data.tissue.eq(tissue) & data.series.eq(series)]
            avg = panel[panel.method.eq('stage means')]
            spread = panel[panel.method.eq('specimen envelope')]
            ax.fill_between(spread.inclusion, spread[variable+'_min'], spread[variable+'_max'],
                            color=color, alpha=.13, linewidth=0)
            ax.plot(avg.inclusion, avg[variable+'_min'], color=color, ls=style, label=tissue.capitalize())
        ax.set_title(f'{chr(97+row*2+col)}   {series} RNA', loc='left', fontweight='bold')
        ax.set_xlim(30,80)
        if row: ax.set_xlabel('Exon inclusion threshold (%)')
        else: ax.tick_params(labelbottom=False)
axes[0,0].set_ylabel('First crossing (embryonic day)')
axes[1,0].set_ylabel('Protection at RNA crossing (%)')
axes[1,0].set_ylim(0,100)
axes[0,0].legend(frameon=False, loc='upper left', fontsize=7)
components = pd.read_table(root / 'trajectory_dync1i2_timing_components.tsv')
features = [165,170,198,180]
for col,tissue in enumerate(['hindbrain','midbrain']):
    ax = axes[2,col]
    panel = components.query("inclusion == 50 and a == 'forebrain' and b == @tissue")
    for j,fid in enumerate(features):
        for series,offset in [('ENCODE',-.13),('GSE100685',.13)]:
            v = panel[panel.fid.eq(fid) & panel.series.eq(series)].iloc[0]
            y = j + offset
            ax.plot([v.same_day,v.observed],[y,y], color='.5', lw=1)
            ax.scatter(v.same_day,y,s=19,facecolor='white',edgecolor='#236967',zorder=3,
                       label='Same day' if j==0 and offset<0 else None)
            ax.scatter(v.observed,y,s=19,color='#a44821',marker='|',zorder=4,
                       label='At RNA crossing' if j==0 and offset<0 else None)
    ax.axvline(0,color='.65',lw=.7,ls=':')
    ax.set(yticks=range(4),yticklabels=['Focal CpG','Local triplet','Distant CpG','Distant triplet'],
           ylim=(3.65,-.6), xlim=(-35,57),xlabel='Protection difference (pp)')
    ax.set_title(f'{chr(101+col)}   {tissue.capitalize()} minus forebrain',loc='left',fontweight='bold')
axes[2,0].legend(frameon=False, loc='lower right', fontsize=6)
for ext in ['pdf','svg']:
    fig.savefig(root / f'trajectory_dync1i2_crossing_figure.{ext}')
