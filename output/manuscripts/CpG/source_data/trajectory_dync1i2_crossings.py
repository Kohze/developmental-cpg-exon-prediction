"""Estimate focal CpG protection at the first ascending RNA inclusion crossing."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
ages = np.arange(10.5, 17)
stages = [f'E{age}' for age in ages]
rna = pd.read_table(root / 'trajectory_dync1i2_junction_counts.tsv')
for edge in ['left', 'right']:
    depth = rna[edge + '_total']
    rna[edge] = (100 * rna[edge + '_inc'] / depth).where(depth >= 20)
rna['value'] = (rna.left + rna.right) / 2
dna = pd.read_table(root / 'trajectory_dync1i2_methylation.tsv').copy()
pairs = pd.read_table(root / 'cpg_discovery_depth_matched_pairs.tsv' if
                      (root / 'cpg_discovery_depth_matched_pairs.tsv').exists() else
                      root.parent / 'all_switches_dec01/cpg_discovery_depth_matched_pairs.tsv')
pairs = pairs[pairs.fid.isin([165,170])]
assert set(zip(pairs.fid,pairs.fid_other)) == {(165,198),(170,180)}
for column in ['signs','signs_other']:
    assert all(set(str(signs).split(',')) == {'-1'} for signs in pairs[column])
dna['value'] = 100 - dna['mean']

def pools(frame):
    return [frame.loc[frame.stage.eq(stage), 'value'].dropna().to_numpy() for stage in stages]

def first_cross(paths, target):
    # If already above threshold at the first measurement the first crossing is left-censored.
    valid = (paths[:, :-1] < target) & (paths[:, 1:] >= target)
    keep = valid.any(axis=1) & (paths[:, 0] < target)
    idx = np.argmax(valid[keep], axis=1)
    p = paths[keep]
    left = p[np.arange(len(idx)), idx]
    weight = (target - left) / (p[np.arange(len(idx)), idx+1] - left)
    return idx, weight

rows = []
for fid in [165,170,198,180]:
    for tissue in ['forebrain','hindbrain','midbrain']:
        methyl = pools(dna[dna.tissue.eq(tissue) & dna.fid.eq(fid)])
        assert all(len(v) == 2 for v in methyl)
        for series in ['ENCODE','GSE100685']:
            usage = pools(rna[rna.tissue.eq(tissue) & rna.series.eq(series)])
            assert all(len(v) in (1,2) for v in usage)
            for method in ['stage means','specimen envelope']:
                paths = (np.array([[v.mean() for v in usage]]) if method == 'stage means'
                         else np.array(list(product(*usage))))
                low, high = ((np.mean,np.mean) if method == 'stage means' else (np.min,np.max))
                lo = np.array([low(v) for v in methyl])
                hi = np.array([high(v) for v in methyl])
                for threshold in range(30,81):
                    idx,w = first_cross(paths,threshold)
                    if len(idx):
                        day = ages[idx] + w
                        lower = ((1-w)*lo[idx] + w*lo[idx+1]).min()
                        upper = ((1-w)*hi[idx] + w*hi[idx+1]).max()
                        day_min, day_max = day.min(), day.max()
                        endpoint_min = np.minimum(lo[idx], lo[idx+1]).min()
                        endpoint_max = np.maximum(hi[idx], hi[idx+1]).max()
                    else:
                        day_min = day_max = lower = upper = endpoint_min = endpoint_max = np.nan
                    rows.append(dict(fid=fid,tissue=tissue,series=series,method=method,inclusion=threshold,
                                     n_paths=len(paths),n_cross=len(idx),day_min=day_min,day_max=day_max,
                                     protection_min=lower,protection_max=upper,endpoint_min=endpoint_min,endpoint_max=endpoint_max))
out = pd.DataFrame(rows)
out.to_csv(root / 'trajectory_dync1i2_all_feature_crossings.tsv', sep='\t', index=False)
out.query('fid == 165').drop(columns='fid').to_csv(root / 'trajectory_dync1i2_crossings.tsv', sep='\t', index=False)
print(out.query("inclusion == 50 and method == 'stage means'").pivot(index=['fid','series'],columns='tissue',values='protection_min').round(1))
