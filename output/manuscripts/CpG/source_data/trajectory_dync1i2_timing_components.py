"""Separate tissue and timing contributions to the methylation contrast at equal RNA usage."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
cross = pd.read_table(root / 'trajectory_dync1i2_all_feature_crossings.tsv')
cross = cross[cross.method.eq('stage means')].set_index(['fid','series','inclusion','tissue'])
dna = pd.read_table(root / 'trajectory_dync1i2_methylation.tsv')
dna = dna[dna.stage.str.startswith('E')].copy()
dna['age'] = dna.stage.str.slice(1).astype(float)
dna['protection'] = 100 - dna['mean']
curves = dna.groupby(['fid','tissue','age']).protection.mean()
rows = []
for (fid,series,threshold), group in cross.groupby(level=['fid','series','inclusion']):
    data = group.droplevel(['fid','series','inclusion'])
    for a,b in combinations(['forebrain','hindbrain','midbrain'],2):
        ta,tb = data.day_min.loc[[a,b]]
        if not np.isfinite(ta+tb): continue
        pa,pb = curves.loc[fid,a], curves.loc[fid,b]
        aa,ab = np.interp([ta,tb],pa.index,pa)
        ba,bb = np.interp([ta,tb],pb.index,pb)
        tissue = ((ba-aa)+(bb-ab))/2
        timing = ((ab-aa)+(bb-ba))/2
        observed = data.protection_min[b]-data.protection_min[a]
        assert np.isclose(tissue+timing,observed)
        rows.append(dict(fid=fid,series=series,inclusion=threshold,a=a,b=b,
                         a_day=ta,b_day=tb,observed=observed,same_day=tissue,
                         different_day=timing,baseline=pb.loc[10.5]-pa.loc[10.5]))
out=pd.DataFrame(rows)
out.to_csv(root / 'trajectory_dync1i2_timing_components.tsv', sep='\t', index=False)
print(out.query("inclusion==50 and a=='forebrain'")[['fid','series','b','observed','same_day','different_day','baseline']].round(1).to_string(index=False))
