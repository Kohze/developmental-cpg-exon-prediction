"""Compare all-anchor and direct-route RNA definitions on identical eligible rows."""
from itertools import product

import numpy as np
import pandas as pd

from shared_age_benchmark import AGE, KEY, OUT, SERIES, SRC, gene_mean, rolling_coefficients


def direct_route_levels():
    counts = pd.read_table(SRC / "external_all_stage_counts.tsv.gz")
    keys = ["event", "tissue", "stage"]
    counts = counts.loc[counts.stage.isin(AGE)].copy()
    fractions = []
    eligible = pd.Series(True, index=counts.index)
    for side in ["left", "right"]:
        inc = counts[side + "_inc"]
        direct = inc + counts[side + "_skip"]
        assert (direct <= counts[side + "_total"]).all()
        eligible &= direct.ge(20)
        fractions.append(inc / direct.where(direct > 0))
    counts["usage"] = 50 * (fractions[0] + fractions[1])
    counts = counts.loc[eligible].sort_values(keys + ["sample_acc"])
    assert not counts.duplicated(keys + ["sample_acc"]).any()
    counts = counts.loc[counts.groupby(keys).sample_acc.transform("size").eq(2)].copy()
    counts["replicate"] = counts.groupby(keys).cumcount()
    counts["age"] = counts.stage.map(AGE)
    return counts.pivot(index=["event","tissue","age"],columns="replicate",values="usage")


def matched_rows():
    rows = pd.read_table(OUT / "trajectory_prior_rna_rows.tsv.gz").merge(
        pd.read_table(OUT / "shared_age_contrasts.tsv"), on=KEY, validate="many_to_one")
    sample = direct_route_levels()
    tissues = rows.pair.str.split(" / ",expand=True)
    for offset, label in [(-1,"early"),(0,"middle"),(1,"late")]:
        stage = []
        for side in [0,1]:
            idx = pd.MultiIndex.from_arrays([rows.event,tissues[side],rows.step+offset])
            values = sample.reindex(idx).to_numpy()
            stage.append(values.mean(axis=1))
            if label == "middle":
                rows[f"direct_h{side}"] = (values[:,1]-values[:,0])/2
        rows["direct_"+label] = stage[1]-stage[0]
    return rows.dropna(subset=["direct_early","direct_middle","direct_late"]).copy()


def estimate(rows, train, test):
    p = rows[train+"_middle"] - rows[train+"_early"]
    y = rows[train+"_late"] - rows[train+"_middle"]
    target = rows[test+"_late"] - rows[test+"_middle"]
    genes = sorted(rows.gene.unique())
    losses = rows[KEY].assign(zero=target.abs())
    for design, sign in [("same",-1),("different",1)]:
        assignments = []
        for i,j in product([-1,1],repeat=2):
            shift = j*rows[train+"_h1"] - i*rows[train+"_h0"]
            assignments.append(rows.assign(prior=p+shift,observed_enc=y+sign*shift))
        fit = pd.concat(assignments,ignore_index=True)
        for rule, add_local in [("rna",False),("combined",True)]:
            w = rolling_coefficients(fit,genes,20,add_local)
            pred = p*rows.gene.map(w.rna) + rows.local_pred_enc*rows.gene.map(w.local)
            losses[design+"_"+rule] = abs(pred-target)
    return gene_mean(losses)


if __name__ == "__main__":
    rows = matched_rows()
    results = []
    counts = []
    for panel, selected in [("matched",rows),("omit E14.5",rows.loc[rows.step.sub(AGE["E14.5"]).abs()>1])]:
        counts.append([panel,len(selected[KEY].drop_duplicates()),selected.event.nunique(),selected.gene.nunique()])
        for measure, source in [("all anchor","GSE100685"),("direct routes","direct")]:
            for train,test in [("ENCODE",source),(source,"ENCODE")]:
                by_gene = estimate(selected,train,test)
                by_gene = by_gene.assign(panel=panel,definition=measure,training=SERIES[0] if train=="ENCODE" else SERIES[1])
                results.append(by_gene.reset_index())
    data = pd.concat(results,ignore_index=True)
    data.to_csv(OUT/"junction_denominator_genes.tsv",sep="\t",index=False)
    output = data.groupby(["panel","definition","training"]).mean(numeric_only=True)
    output["specimen_gain"] = output.same_rna-output.different_rna
    output["cpg_delta"] = output.different_combined-output.different_rna
    output = output.join(pd.DataFrame(counts,columns=["panel","contrasts","exons","genes"]).set_index("panel"),on="panel")
    output.to_csv(OUT/"junction_denominator_summary.tsv",sep="\t")
    print(output.round(4).to_string())
