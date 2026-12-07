"""Audit Tmem184b cardiac splice boundaries and paired CpG scores in matched biosamples."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
def read(name):
    return pd.read_table(root / name)

event, = read("trajectory_exchange_matched_timing.tsv").query("gene == 'Tmem184b'").event.unique()
rna = read("trajectory_exchange_junction_specimens.tsv.gz").query(
    "series == 'ENCODE' and tissue == 'heart' and event == @event"
).copy()
for side in ("left", "right"):
    counts = rna[side + "_inc"]
    depth = counts + rna.skipping
    rna = rna.loc[depth >= 20].copy()
    rna[side + "_percent"] = 100 * counts / depth
dna = read("trajectory_tmem184b_tissue_dna.tsv").merge(
    read("trajectory_tmem184b_loss_site_specimens.tsv"), on=["accession", "biosample"], validate="one_to_one"
).query("depth >= 5 and loss_depth >= 5")
samples = rna.merge(dna, left_on=["specimen", "stage", "tissue"], right_on=["biosample", "stage", "tissue"], validate="one_to_one")
fit, = read("trajectory_tmem184b_paired_cutoffs.tsv").query("level == 'stage means' and best_train").itertuples()
cut, = read("trajectory_exchange_tmem184b_threshold_specimens.tsv").cutoff.unique()
samples["score"] = fit.weight * samples.protection + (1 - fit.weight) * (100 - samples.loss_protection)
samples["both_boundaries_high"] = samples[["left_percent", "right_percent"]].min(axis=1) >= cut
samples["score_high"] = samples.score >= fit.cutoff
samples.sort_values(["stage", "specimen"]).to_csv(root / "trajectory_tmem184b_heart_matched.tsv", sep="\t", index=False)
print(samples.groupby("stage").agg(n=("score","size"), high=("both_boundaries_high","sum"), score_high=("score_high","sum")))
