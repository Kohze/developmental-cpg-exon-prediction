"""Compare frozen multi-CpG and single-site forecasts within discovery region and RNA outcome."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
metadata = root / 'cpg_discovery_depth_matched_pairs.tsv'
if not metadata.exists():
    metadata = root.parent / 'all_switches_dec01' / metadata.name
features = pd.read_table(metadata)[['fid', 'region', 'positions', 'first', 'last']]
keys = ['gene', 'event', 'discovery', 'first', 'last', 'region', 'tissue', 'step']
gene_scores = []
for series, file in [('ENCODE', 'trajectory_predictions.tsv.gz'), ('GSE100685', 'external_trajectory_predictions.tsv.gz')]:
    data = pd.read_table(root / file).merge(features, on='fid', validate='many_to_one')
    pairs = data[data.feature.eq('single')].merge(data[data.feature.ne('single')], on=keys, suffixes=('_single', '_pattern'))
    assert np.array_equal(pairs.observed_single, pairs.observed_pattern)
    pairs['member'] = [s in p.split(',') for s, p in zip(pairs.positions_single, pairs.positions_pattern)]
    pairs['difference'] = pairs.local_error_pattern - pairs.local_error_single
    for (feature, member), subset in pairs.groupby(['feature_pattern', 'member']):
        levels = ['gene', 'event', 'tissue', 'step']
        score = subset.groupby(levels).difference.mean()
        for i in [3, 2, 1]:
            score = score.groupby(levels[:i]).mean()
        counts = subset.groupby('gene').size()
        gene_scores.extend(dict(series=series, feature=feature, member=member, gene=gene,
                               comparisons=counts[gene], difference=value) for gene, value in score.items())
scores = pd.DataFrame(gene_scores)
scores.to_csv(root / 'trajectory_pattern_comparison_genes.tsv', sep='\t', index=False)
fig = plt.figure(figsize=(7.15, 7.65), layout='constrained')
grid = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.05])
panels = np.array([[fig.add_subplot(grid[i,j]) for j in range(2)] for i in range(2)])
axes = panels[0]
axes[1].sharey(axes[0])
axes[1].tick_params(labelleft=False)
for ax, (member, title, letter) in zip(axes, [(True,'Single CpG belongs to pattern','a'), (False,'Single CpG elsewhere in region','b')]):
    for index, (feature, series) in enumerate([(f,s) for f in ['same_direction','opposite_directions'] for s in ['ENCODE','GSE100685']]):
        v = scores.query('member == @member and series == @series and feature == @feature').sort_values('difference')
        y = 3-index
        color = '#00746d' if series=='ENCODE' else '#ad592d'
        ax.scatter(v.difference, y+np.linspace(-.12,.12,len(v)), s=16, alpha=.62, color=color)
        ax.scatter(v.difference.mean(),y,marker='D',s=32,color='black',zorder=4)
        print(member,feature,series,len(v),v.comparisons.sum(),round(v.difference.mean(),3))
    ax.axvline(0,color='.55',lw=.8,ls='--',zorder=0)
    ax.set(title=title, xlabel='Pattern minus single-site error (pp)',ylim=(-.6,3.55))
    ax.text(-.02,1.12,letter,transform=ax.transAxes,fontweight='bold',size=13)
    ax.spines[['top','right']].set_visible(False)
axes[0].set_yticks(range(4),['Opposed · external','Opposed · ENCODE','Together · external','Together · ENCODE'])
bounds=[a.get_xlim() for a in axes]
for ax in axes: ax.set_xlim(min(x[0] for x in bounds),max(x[1] for x in bounds))
disjoint = pd.read_table(root/'trajectory_pattern_decomposition_genes.tsv')
disjoint = disjoint[disjoint['subset'].eq('disjoint endpoints')]
for ax, (series, letter) in zip(panels[1], [('ENCODE','c'), ('GSE100685','d')]):
    g = disjoint[disjoint.series.eq(series)].set_index('gene')
    errors = g[['single','pattern']].sub(g.unchanged, axis=0)
    for single, pattern in errors.itertuples(index=False, name=None):
        ax.plot([0,1], [single,pattern], lw=.8, marker='o', ms=2.8, color='#7a8b92', alpha=.8)
    ax.plot([0,1], errors.mean(), color='#171819', lw=2, marker='D', ms=4)
    ax.axhline(0, color='.5', lw=.8, ls='--', zorder=0)
    ax.set(title=series, xlim=(-.19,1.19), xticks=[0,1], xticklabels=['Single CpG','CpG pattern'])
    ax.text(-.02,1.12,letter,transform=ax.transAxes,fontweight='bold',size=13)
    ax.spines[['top','right']].set_visible(False)
low, high = zip(*(ax.get_ylim() for ax in panels[1]))
for ax in panels[1]: ax.set_ylim(min(low), max(high))
panels[1,0].set_ylabel('Error minus unchanged usage (pp)')
common_ax = fig.add_subplot(grid[2,:])
shared = pd.read_table(root/'trajectory_pattern_decomposition_genes.tsv')
shared = shared[shared['subset'].eq('disjoint, shared predictions')].copy()
shared['excess'] = shared.pattern - shared.unchanged
wide = shared.pivot(index='gene',columns='series',values='excess').sort_values('ENCODE')
pos = np.arange(len(wide))
common_ax.axhline(0,color='.45',lw=.8,ls='--')
common_ax.vlines(pos,wide.ENCODE,wide.GSE100685,color='.7',lw=1)
common_ax.scatter(pos,wide.ENCODE,s=20,color='#00746d',label='ENCODE')
common_ax.scatter(pos,wide.GSE100685,s=23,marker='x',color='#ad592d',label='External')
common_ax.set_xticks(pos,wide.index,rotation=35,ha='right',fontsize=8)
common_ax.set(ylabel='Pattern error minus\nunchanged usage (pp)')
common_ax.set_title('e    Identical forecasts in both RNA series',loc='left',size=11,weight='bold')
common_ax.legend(frameon=False,ncol=2,fontsize=8,loc='upper left')
common_ax.spines[['top','right']].set_visible(False)
for ext in ['pdf','svg']: fig.savefig(root / ('trajectory_pattern_comparison_figure.'+ext))
