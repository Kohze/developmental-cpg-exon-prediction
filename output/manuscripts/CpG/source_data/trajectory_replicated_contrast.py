"""Characterize CpG forecasts conditional on replicated tissue contrasts in both RNA series."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
raw = pd.read_table(root / 'trajectory_all_tissue_differences.tsv.gz')
keys = ['gene', 'event', 'pair', 'step']
rna = ['observed_enc', 'observed_ext']
pred = ['local_pred_enc', 'control_pred_enc']
assert raw.groupby(keys)[rna].nunique().eq(1).all().all()
data = raw.groupby(keys)[rna + pred].mean().reset_index()
same = data.observed_enc * data.observed_ext > 0
data['replicated_magnitude'] = data[rna].abs().min(axis=1).where(same, 0)
for label, column in zip(['local', 'distant'], pred):
    data[label] = (1 + np.sign(data[column] * data.observed_ext)) / 2
data['local_minus_distant'] = data.local - data.distant
scores = ['local', 'distant', 'local_minus_distant']
# Draw a comparator gene uniformly at the same tissue pair and step, then one
# of its exon forecasts uniformly. No RNA outcome selects comparator genes.
gene_sign = data.assign(sign=np.sign(data.local_pred_enc)).groupby(['pair','step','gene']).sign.mean()
pool = gene_sign.groupby(level=['pair','step'])
other = (pool.transform('sum') - gene_sign) / (pool.transform('size') - 1)
data = data.join(other.rename('other_gene_expected_sign'), on=['pair','step','gene'])
data['other_gene'] = (1 + np.sign(data.observed_ext)*data.other_gene_expected_sign)/2
data['local_minus_other_gene'] = data.local - data.other_gene
scores += ['other_gene','local_minus_other_gene']
results = []
genes = []
for threshold in [5, 10, 15]:
    eligible = data[data.replicated_magnitude >= threshold]
    for columns, frame in [(scores[:3],eligible),(scores[3:],eligible.dropna(subset=['other_gene']))]:
        summaries = frame.groupby(keys[:3])[columns].mean().groupby(keys[:2]).mean().groupby('gene').mean()
        genes.append(summaries.assign(threshold=threshold, comparator_set=columns[0]))
        rng = np.random.default_rng(20261202)
        draws = summaries.to_numpy()[rng.integers(len(summaries), size=(10000,len(summaries)))].mean(axis=1)
        for i, score in enumerate(columns):
            low, high = np.quantile(draws[:,i],[.025,.975])
            results.append(dict(threshold=threshold, predictor=score, contrasts=len(frame),genes=len(summaries),
                                agreement=summaries[score].mean(), low=low, high=high))
data.to_csv(root/'trajectory_replicated_contrast_events.tsv',sep='\t',index=False)
pd.concat(genes).to_csv(root/'trajectory_replicated_contrast_genes.tsv',sep='\t')
result = pd.DataFrame(results)
result.to_csv(root/'trajectory_replicated_contrast_summary.tsv',sep='\t',index=False)
print(result.round(3).to_string(index=False))
v=data.query('replicated_magnitude>=10')
print(v.groupby('pair').size())
print(v.groupby('gene').size().sort_values().tail())

# Identify the tissue contributing the larger absolute RNA change in each series.
selected = data[(data.replicated_magnitude >= 15) & data.pair.str.contains('liver')].copy()
selected['brain'] = selected.pair.str.replace('liver', '', regex=False).str.replace('/', '', regex=False).str.strip()
for label, filename in [('enc','trajectory_predictions.tsv.gz'), ('ext','external_trajectory_predictions.tsv.gz')]:
    calls = pd.read_table(root/filename)
    by_tissue = calls.groupby(['gene','event','step','tissue'])['observed']
    assert by_tissue.nunique().max() == 1
    change = by_tissue.first()
    for tissue in ['liver','brain']:
        tissues = selected.brain if tissue=='brain' else ['liver']*len(selected)
        ids = pd.MultiIndex.from_arrays([selected.gene,selected.event,selected.step,tissues])
        selected[f'{tissue}_{label}'] = change.loc[ids].to_numpy()
    reconstructed = np.where(selected.pair.str.startswith('liver'),
                             selected['brain_'+label]-selected['liver_'+label],
                             selected['liver_'+label]-selected['brain_'+label])
    np.testing.assert_allclose(reconstructed,selected['observed_'+label])
    selected['larger_'+label] = np.where(selected['liver_'+label].abs()>selected['brain_'+label].abs(),'liver','brain')
    assert (selected['liver_'+label].abs()!=selected['brain_'+label].abs()).all()
selected.to_csv(root/'trajectory_replicated_contrast_tissue_components.tsv',sep='\t',index=False)
print(pd.crosstab(selected.larger_enc,selected.larger_ext))
print('E13.5 only')
print(pd.crosstab(selected[selected.step==2].larger_enc,selected[selected.step==2].larger_ext))
print(selected[['liver_enc','brain_enc','liver_ext','brain_ext']].abs().median())

