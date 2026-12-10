"""Fit the RNA-only benchmark under independent, reused and complementary specimen assignments."""
from itertools import product

import numpy as np
import pandas as pd

from refit_gene_bootstrap import gene_losses, refit
from shared_age_benchmark import KEY, OUT, SERIES, attach, gene_mean


# The RNA-only grid breaks ties towards a smaller absolute coefficient.
GRID = np.asarray([(w, 0.) for w in sorted(np.arange(-20, 21) / 20, key=lambda w: (abs(w), w))])
CHOICES = list(product([-1, 1], repeat=2))
PAIRS = {
    'reuse': [(pair, pair) for pair in CHOICES],
    'complement': [(pair, (-pair[0], -pair[1])) for pair in CHOICES],
    'independent': list(product(CHOICES, repeat=2)),
}


def training_errors(rows, series, design):
    # Add a middle-age offset to the change ending there and subtract the
    # next selected offset from the change starting there.
    prior = rows[series + '_prior'].to_numpy()
    target = rows[series + '_target'].to_numpy()
    offsets = {pair: (pair[1] * rows[series + '_h1'] - pair[0] * rows[series + '_h0']).to_numpy()
               for pair in CHOICES}
    pairs = PAIRS[design]
    feature = np.zeros(len(rows))
    return np.mean([gene_losses(rows, prior + offsets[first], feature, target - offsets[second], GRID)
                    for first, second in pairs], axis=0)


def developmental_benchmark():
    features = pd.read_table(OUT / 'trajectory_prior_rna_rows.tsv.gz')
    # The RNA-only objective is identical for every feature attached to a contrast.
    assert features.groupby(KEY)[['prior', 'observed_enc', 'observed_ext']].nunique().eq(1).all().all()
    rows = features.drop_duplicates(KEY).sort_values(KEY).reset_index(drop=True)
    for series, observed in zip(SERIES, ['observed_enc', 'observed_ext']):
        attach(rows, series)
        np.testing.assert_allclose(rows[series + '_target'], rows[observed], atol=.001)
    np.testing.assert_allclose(rows.ENCODE_prior, rows.prior, atol=.001)
    genes = pd.Index(rows.gene.unique())
    n = len(genes)
    rng = np.random.default_rng(20261208)
    counts = np.vstack([np.ones(n, dtype=int), rng.multinomial(n, np.full(n, 1/n), size=2000)])
    weights, scores, comparisons = [], [], []
    steps = sorted(rows.step.unique())
    for series, test_series in [SERIES, SERIES[::-1]]:
        test_args = (rows, rows[series + '_prior'].to_numpy(), np.zeros(len(rows)),
                     rows[test_series + '_target'].to_numpy(), GRID)
        test_full = gene_losses(*test_args)
        zero = counts @ test_full[:, 0] / n
        for fold, held_steps in [('all', [None]), ('disjoint', steps)]:
            losses = {'zero': zero}
            for design in PAIRS:
                total = np.zeros(len(counts))
                observed_weights = []
                for step in held_steps:
                    training = rows if step is None else rows[rows.step.sub(step).abs() > 2]
                    testing = test_full if step is None else gene_losses(*test_args, score_mask=rows.step.eq(step))
                    matrix = np.zeros_like(test_full)
                    matrix[genes.get_indexer(training.gene.unique())] = training_errors(training, series, design)
                    total += refit(matrix, testing, counts)

                    # The first draw uses each observed gene once. Subtract the held gene's
                    # complete objective across events, tissue pairs and dates.
                    held_losses = matrix.sum(axis=0) - matrix
                    best = (held_losses <= held_losses.min(axis=1, keepdims=True) + 1e-10).argmax(axis=1)
                    scored_genes = genes if step is None else rows.loc[rows.step.eq(step), 'gene'].unique()
                    for gene in scored_genes:
                        w = GRID[best[genes.get_loc(gene)], 0]
                        observed_weights.append(w)
                        weights.append((series, fold, design, 0 if step is None else step, gene, w))
                losses[design] = total
                scores.append((series, fold, design, len(observed_weights),
                               np.median(observed_weights), total[0], zero[0]))
            for rule, reference in [('independent', 'reuse'), ('independent', 'zero'),
                                    ('complement', 'independent'), ('complement', 'reuse')]:
                delta = losses[rule] - losses[reference]
                comparisons.append((series, fold, rule, reference, delta[0],
                                    *np.quantile(delta[1:], [.025, .975]), len(counts) - 1))
    weights = pd.DataFrame(weights, columns='training fold design step gene weight'.split())
    weights.to_csv(OUT / 'independent_middle_weights.tsv', sep='\t', index=False)
    pd.DataFrame(scores, columns='training fold design fits median_weight mae zero_mae'.split()).to_csv(
        OUT / 'independent_middle_scores.tsv', sep='\t', index=False)
    pd.DataFrame(comparisons, columns='training fold rule reference difference low high refits'.split()).to_csv(
        OUT / 'independent_middle_refits.tsv', sep='\t', index=False)
    return weights


def atlas_transfer(weights):
    rows = pd.read_table(OUT / 'organ_atlas_contrasts.tsv').sort_values(KEY).reset_index(drop=True)
    assert not rows.duplicated(KEY).any()
    losses = rows[KEY].assign(zero=rows.atlas_target.abs())
    for (fold, design), selected in weights[weights.training.eq('ENCODE')].groupby(['fold', 'design']):
        keys = ['gene'] if fold == 'all' else ['gene', 'step']
        joined = rows.merge(selected[keys + ['weight']], on=keys, how='left', validate='many_to_one')
        assert joined.weight.notna().all()
        losses[fold + '_' + design] = (joined.weight * joined.prior - joined.atlas_target).abs()
    switch = ((rows.pair.str.contains('forebrain') & rows.step.eq(2))
              | (rows.pair.str.contains('hindbrain') & rows.step.eq(5)))
    records = []
    for panel, frame in [('all mapped', losses), ('stable target dissections', losses[~switch])]:
        errors = gene_mean(frame)
        rng = np.random.default_rng(20261210)
        draws = rng.integers(len(errors), size=(10000, len(errors)))
        for fold in ['all', 'disjoint']:
            for rule, reference in [('independent', 'zero'), ('independent', 'reuse'), ('complement', 'independent')]:
                a = errors[fold + '_' + rule]
                b = errors.zero if reference == 'zero' else errors[fold + '_' + reference]
                delta = (a - b).to_numpy()
                low, high = np.quantile(delta[draws].mean(axis=1), [.025, .975])
                records.append((panel, fold, rule, reference, len(errors), len(frame), a.mean(), b.mean(),
                                delta.mean(), low, high, len(draws)))
    columns = 'panel fold rule reference genes contrasts rule_mae reference_mae difference low high draws'.split()
    pd.DataFrame(records, columns=columns).to_csv(OUT / 'independent_middle_atlas.tsv', sep='\t', index=False)


if __name__ == '__main__':
    atlas_transfer(developmental_benchmark())
