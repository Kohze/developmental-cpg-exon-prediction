"""Audit where the constituent-matched concordant-pattern error advantage comes from."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
metadata = root / 'cpg_discovery_depth_matched_pairs.tsv'
if not metadata.exists():
    metadata = root.parent / 'all_switches_dec01' / metadata.name
features = pd.read_table(metadata)[['fid', 'region', 'positions', 'first', 'last']]
keys = ['gene', 'event', 'discovery', 'first', 'last', 'region', 'tissue', 'step']
rows = []
genes = []
common = {}
for series, file in [('ENCODE', 'trajectory_predictions.tsv.gz'), ('GSE100685', 'external_trajectory_predictions.tsv.gz')]:
    data = pd.read_table(root / file).merge(features, on='fid', validate='many_to_one')
    pairs = data[data.feature.eq('single')].merge(data[data.feature.eq('same_direction')], on=keys, suffixes=('_single', '_pattern'))
    pairs = pairs[[s in p.split(',') for s, p in zip(pairs.positions_single, pairs.positions_pattern)]].copy()
    assert np.array_equal(pairs.observed_single, pairs.observed_pattern)
    assert (pairs['last'] == pairs['first'] + 1).all()
    # Discovery is always prenatal. The ordinal end of the last test interval represents birth.
    day = 10.5 + pairs.step
    obs = pairs.observed_single
    metrics = ['unchanged', 'control']
    pairs['unchanged'] = obs.abs()
    pairs['control'] = pairs.control_error_pattern
    for model in ['single', 'pattern']:
        pred = pairs['local_pred_' + model]
        size = pred.abs()
        captured = np.minimum(size, obs.abs()).where(pred * obs > 0, 0)
        pairs[model] = (obs - pred).abs()
        pairs[model + '_size'] = size
        pairs[model + '_overlap'] = captured
        metrics.extend([model, model + '_size', model + '_overlap'])
        np.testing.assert_allclose(pairs[model], obs.abs() + size - 2*captured)
    for subset, keep in [('all', day.notna()), ('different interval', day.ne(pairs['first'])),
                         ('disjoint endpoints', (day > pairs['last']) | (day+1 < pairs['first']))]:
        part = pairs[keep]
        if subset == 'disjoint endpoints':
            match = ['gene','event','fid_single','fid_pattern','discovery','tissue','step']
            common[series] = part.set_index(match, verify_integrity=True)[metrics]
        keys2 = ['gene', 'event', 'tissue', 'step']
        g = part.groupby(keys2)[metrics].mean()
        for i in [3, 2, 1]:
            g = g.groupby(keys2[:i]).mean()
        genes.append(g.assign(series=series, subset=subset).reset_index())
        means = g.mean().to_dict()
        rows.append(dict(series=series, subset=subset, comparisons=len(part), genes=len(g),
                         pattern_beats_zero=int((g.pattern < g.unchanged).sum()),
                         pattern_beats_single=int((g.pattern < g.single).sum()), **means))
matched = common['ENCODE'].index.intersection(common['GSE100685'].index)
assert len(matched)
for series, frame in common.items():
    part = frame.loc[matched].reset_index()
    levels = ['gene','event','tissue','step']
    g = part.groupby(levels)[metrics].mean()
    for i in [3,2,1]:
        g = g.groupby(levels[:i]).mean()
    genes.append(g.assign(series=series, subset='disjoint, shared predictions').reset_index())
    rows.append(dict(series=series, subset='disjoint, shared predictions', comparisons=len(part), genes=len(g),
                     pattern_beats_zero=int((g.pattern < g.unchanged).sum()),
                     pattern_beats_single=int((g.pattern < g.single).sum()), **g.mean().to_dict()))

summary = pd.DataFrame(rows)
summary.to_csv(root/'trajectory_pattern_decomposition.tsv', sep='\t', index=False)
pd.concat(genes).to_csv(root/'trajectory_pattern_decomposition_genes.tsv', sep='\t', index=False)
print(summary.round(3).to_string(index=False))

