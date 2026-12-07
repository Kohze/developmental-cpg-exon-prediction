"""Evaluate the incremental CpG forecast for each tissue pair with simultaneous gene-bootstrap intervals."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
data = pd.read_table(root / "trajectory_prior_rna_rows.tsv.gz")
fits = pd.read_table(root / "trajectory_prior_rna_weights.tsv").query("training == 'observed_enc'")
keys = ["gene", "event", "pair", "step"]
errors = {}
for model in ["prior only", "prior + local"]:
    d = data.merge(fits.loc[fits.model == model], on="gene", validate="many_to_one")
    assert len(d) == len(data)
    err = (d.prior*d.rna_weight + d.local_pred_enc*d.cpg_weight - d.observed_ext).abs()
    by_step = d.assign(error=err).groupby(keys).error.mean()
    errors[model] = by_step.groupby(level=["gene", "event", "pair"]).mean().groupby(level=["gene", "pair"]).mean().unstack()
changes = errors["prior + local"] - errors["prior only"]
point = changes.mean()
# Reuse each gene's bootstrap multiplicity across tissue pairs, preserving unequal coverage.
rng = np.random.default_rng(20261203)
sample_counts = rng.multinomial(len(changes), np.full(len(changes), 1/len(changes)), size=20000)
denominator = sample_counts @ changes.notna().to_numpy(dtype=float)
assert (denominator > 0).all()
draws = (sample_counts @ changes.fillna(0).to_numpy()) / denominator
se = draws.std(axis=0, ddof=1)
assert (se > 0).all()
radius = np.quantile(np.max(np.abs((draws-point.to_numpy())/se),axis=1), .95) * se
out = pd.DataFrame({"genes":changes.count(), "contrasts":data[keys].drop_duplicates().groupby("pair").size(),
                    "prior_mae":errors["prior only"].mean(), "combined_mae":errors["prior + local"].mean(),
                    "difference":point, "simultaneous_lower":point-radius, "simultaneous_upper":point+radius})
assert out.contrasts.sum() == 654 and len(changes) == 97
out.to_csv(root / "trajectory_pair_incremental_error.tsv", sep="\t")
print(out.round(3).to_string())
