"""Audit tissue ordering and temporal ranking on matched cross-tissue RNA contrasts."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
keys = ['gene', 'event', 'pair']
data = pd.read_table(root / 'trajectory_all_tissue_differences.tsv.gz')
fields = ['observed_ext', 'observed_enc', 'local_pred_enc', 'control_pred_enc']
# Keep the predictor (including the discovery tissue) fixed when differencing dates.
features = keys + ['discovery', 'fid']
assert not data.duplicated(features + ['step']).any()
records = []
for labels, g in data.groupby(keys):
    ids = dict(zip(keys, labels))
    by_step = {step: v.set_index(['discovery','fid'])[fields] for step,v in g.groupby('step')}
    def record(task, step, other, values, n):
        target, *predictions = values
        scores = (1 + np.sign(target) * np.sign(predictions)) / 2
        records.append(dict(**ids, task=task, step=step, other=other, features=n,
                            target=target, local_magnitude=abs(predictions[1]), rna=scores[0], local=scores[1], distant=scores[2]))
    for step, v in by_step.items():
        record('same interval', step, step, v.mean().to_numpy(), len(v))
    for a,b in combinations(sorted(by_step),2):
        x,y = by_step[a].align(by_step[b], join='inner', axis=0)
        if len(x):
            record('date ordering', a, b, (y-x).mean().to_numpy(), len(x))
rows = pd.DataFrame(records)
rows.to_csv(root/'trajectory_tissue_ordering_observations.tsv.gz', sep='\t', index=False)
summaries = []
for name, frame in [('same interval', rows.query("task=='same interval'")),
                    ('same interval, local difference at least 10 pp', rows.query("task=='same interval' and local_magnitude>=10")),
                    ('date ordering', rows.query("task=='date ordering'")),
                    ('disjoint date ordering', rows.query("task=='date ordering' and other-step>1"))]:
    scores = frame.groupby(keys)[['local','distant','rna']].mean().groupby(keys[:2]).mean().groupby('gene').mean()
    scores['local minus distant'] = scores.local - scores.distant
    scores['local minus RNA'] = scores.local - scores.rna
    rng = np.random.default_rng(20261202)
    draws = scores.to_numpy()[rng.integers(len(scores),size=(10000,len(scores)))].mean(axis=1)
    for i, col in enumerate(scores):
        lo,hi = np.quantile(draws[:,i],[.025,.975])
        summaries.append(dict(task=name, predictor=col, comparisons=len(frame), genes=len(scores),
                              target_ties=frame.target.eq(0).sum(), score=scores[col].mean(), lower=lo, upper=hi))
summary=pd.DataFrame(summaries)
summary.to_csv(root/'trajectory_tissue_ordering_summary.tsv', sep='\t', index=False)
print(summary.round(3).to_string(index=False))
