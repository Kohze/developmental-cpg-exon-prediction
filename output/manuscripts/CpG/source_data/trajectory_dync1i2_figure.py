"""Plot Dync1i2 developmental changes and sensitivity of peak dates to specimen choice."""
from itertools import product
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
intervals = pd.read_table(root / 'trajectory_dync1i2_intervals.tsv')
rna = pd.read_table(root / 'trajectory_dync1i2_junction_counts.tsv')
for edge in ['left', 'right']:
    depth = rna[edge + '_total']
    rna[edge] = (100 * rna[edge + '_inc'] / depth).where(depth >= 20)
rna['value'] = (rna.left + rna.right) / 2
dna = pd.read_table(root / 'trajectory_dync1i2_methylation.tsv').query('fid == 165')
specimens = pd.concat([rna, dna.rename(columns={'mean': 'value'}).assign(series='single')])
stages = [f'E{d}.5' for d in range(10, 17)]
order = stages[1:] + ['P0']
measures = [('ENCODE', 'ENCODE RNA', '#184f70', 'o'), ('GSE100685', 'Independent RNA', '#ad5028', '^'),
            ('single', 'Focal CpG loss', '#297865', 's')]
plt.rcParams.update({'font.size': 8, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(2, 3, figsize=(9.0, 4.65), layout='constrained',
                         gridspec_kw={'height_ratios': [1.5, 1]})
rows = []
for i, tissue in enumerate(['forebrain', 'hindbrain', 'midbrain']):
    ax, heat = axes[:, i]
    data = intervals.query('tissue == @tissue').set_index('end').reindex(order)
    scores = []
    for key, label, color, marker in measures:
        ax.plot(range(7), data[key], color=color, marker=marker, lw=1.2, ms=4, label=label)
        pool = specimens.query('tissue == @tissue and series == @key')
        samples = [pool.loc[pool.stage.eq(stage), 'value'].dropna().to_numpy() for stage in stages]
        weights = np.zeros(6)
        n = 0
        if all(map(len, samples)):
            for choice in product(*samples):
                change = np.diff(choice)
                winners = np.isclose(change, change.max(), atol=1e-10, rtol=0)
                weights += winners / winners.sum()
                n += 1
        freq = 100 * weights / n if n else np.full(6, np.nan)
        scores.append(freq)
        rows.extend((tissue, key, end, n, f) for end, f in zip(stages[1:], freq))
    ax.axhline(0, color='.6', lw=.7, ls=':')
    ax.axvline(5.5, color='.7', lw=.8, ls='--')
    ax.set(ylim=(-21, 36), xticks=range(7), xticklabels=order)
    ax.tick_params(axis='x', labelrotation=55)
    ax.set_title(f'{chr(97+i)}   {tissue.capitalize()}', loc='left', fontweight='bold')
    heat.imshow(scores, cmap='Blues', norm=Normalize(0, 100), aspect='auto')
    for row, vals in enumerate(scores):
        for col, val in enumerate(vals):
            heat.text(col, row, f'{val:.0f}' if np.isfinite(val) else '–', ha='center',
                      va='center', color='white' if val > 54 else '.15', fontsize=7)
    heat.set(xticks=range(6), xticklabels=stages[1:], yticks=range(3),
             yticklabels=[m[1] for m in measures] if i == 0 else [])
    heat.tick_params(axis='x', labelrotation=55)
    heat.set_title(f'{chr(100+i)}   Peak-date frequency (%)', loc='left', fontsize=9, fontweight='bold')
axes[0, 0].set_ylabel('Change since preceding stage (pp)')
axes[0, 2].legend(fontsize=7, frameon=False, loc='upper right')
fig.supxlabel('Stage at end of interval', fontsize=9)
for ext in ('svg', 'pdf'):
    fig.savefig(root / f'trajectory_dync1i2_figure.{ext}')
pd.DataFrame(rows, columns=['tissue','series','end','combinations','peak_percent']).to_csv(
    root / 'trajectory_dync1i2_peak_sensitivity.tsv', sep='\t', index=False)
