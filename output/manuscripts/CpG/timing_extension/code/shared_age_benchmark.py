"""Rebuild paired baseline errors and the two-specimen shared-age experiment."""
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from calibration_audit import KEY, gene_mean, rolling_coefficients


OUT = Path(__file__).resolve().parents[1] / "source_data"
SRC = OUT.parents[1] / "source_data"
AGE = {label:i for i,label in enumerate([f"E{i}.5" for i in range(10,17)] + ["P0"])}
SERIES = ["ENCODE", "GSE100685"]


def specimen_levels(series):
    if series == "ENCODE":
        data = pd.read_table(SRC / "trajectory_tissue_transfer_specimens.tsv.gz")
        for side in ["left","right"]:
            data[side+"_inc"] = data[side+"_inclusion"]
            data[side+"_total"] = data[side+"_inc"] + data.skipping
    else:
        data = pd.read_table(SRC / "external_all_stage_counts.tsv.gz").rename(columns={"sample_acc":"biosample"})
    data = data.loc[data.stage.isin(AGE) & data[["left_total","right_total"]].min(axis=1).ge(20)].copy()
    data["age"] = data.stage.map(AGE)
    data["usage"] = 50 * (data.left_inc/data.left_total + data.right_inc/data.right_total)
    keys = ["event","tissue","age"]
    assert not data.duplicated(keys+["biosample"]).any()
    data = data[data.groupby(keys).biosample.transform("size")==2].sort_values(keys+["biosample"])
    data["replicate"] = data.groupby(keys).cumcount()
    return data.pivot(index=keys,columns="replicate",values="usage")


def attach(rows, series):
    sample = specimen_levels(series)
    tissues = rows.pair.str.split(" / ",expand=True)
    for offset, label in [(-1,"early"),(0,"middle"),(1,"late")]:
        stages = []
        for side in (0,1):
            ids = pd.MultiIndex.from_arrays([rows.event,tissues[side],rows.step+offset])
            stage = sample.reindex(ids).to_numpy()
            stages.append(stage.mean(axis=1))
            if label == "middle":
                rows[f"{series}_h{side}"] = (stage[:,1]-stage[:,0])/2
        rows[f"{series}_{label}"] = stages[1]-stages[0]
    rows[f"{series}_prior"] = rows[f"{series}_middle"]-rows[f"{series}_early"]
    rows[f"{series}_target"] = rows[f"{series}_late"]-rows[f"{series}_middle"]


def summarize(diff):
    values = np.asarray(diff)
    draws = np.random.default_rng(20261208).choice(values,(10000,len(values))).mean(axis=1)
    return [values.mean(), *np.quantile(draws,[.025,.975])]


def main():
    rows = pd.read_table(OUT/"trajectory_prior_rna_rows.tsv.gz")
    weights = pd.read_table(OUT/"trajectory_prior_rna_weights.tsv").query('training=="observed_enc"')
    frozen = rows[KEY].copy()
    frozen["zero"] = rows.observed_ext.abs()
    frozen["unscaled"] = (rows.prior-rows.observed_ext).abs()
    for name,model in [("rna","prior only"),("combined","prior + local")]:
        w = weights.loc[weights.model==model].set_index("gene")
        pred = rows.prior*rows.gene.map(w.rna_weight) + rows.local_pred_enc*rows.gene.map(w.cpg_weight)
        frozen[name] = (pred-rows.observed_ext).abs()
    primary = gene_mean(frozen)
    assert np.allclose(primary[["rna","combined"]].mean(),[7.26027688647,7.32228196340])
    primary.to_csv(OUT/"benchmark_genes.tsv",sep="\t")
    absolute = []
    for name in primary:
        absolute.append([name,len(primary),primary[name].mean(),*summarize(primary[name]-primary.zero)])
    pd.DataFrame(absolute,columns=["rule","genes","mae","vs_zero","low","high"]).to_csv(
        OUT/"benchmark_rules.tsv",sep="\t",index=False)

    for series,target in zip(SERIES,["observed_enc","observed_ext"]):
        attach(rows,series)
        reconstructed = rows[[f"{series}_target",target]].dropna()
        assert np.allclose(reconstructed.iloc[:,0],reconstructed.iloc[:,1],atol=.001), series
    check = rows[["ENCODE_prior","prior"]].dropna()
    assert np.allclose(check.iloc[:,0],check.iloc[:,1],atol=.001)
    eligible = rows.dropna(subset=[f"{s}_{k}" for s in SERIES for k in ["prior","target"]]).copy()
    print("Specimen reconstruction:",len(eligible),len(eligible[KEY].drop_duplicates()),eligible.gene.nunique())
    contrasts = eligible[KEY+[f"{s}_{k}" for s in SERIES for k in ["early","middle","late","h0","h1"]]].drop_duplicates()
    assert not contrasts.duplicated(KEY).any()
    contrasts.to_csv(OUT/"shared_age_contrasts.tsv",sep="\t",index=False)
    fit_rows,results,genewise = [],[],[]
    holdout_designs, holdout_log = [],[]
    for train,test in [SERIES,SERIES[::-1]]:
        test_genes = np.sort(eligible.gene.unique())
        p = eligible[f"{train}_prior"]
        y = eligible[f"{train}_target"]
        outcome = eligible[f"{test}_target"]
        half1,half2 = eligible[f"{train}_h0"], eligible[f"{train}_h1"]
        # Swapping the two middle specimens within each tissue reverses the offset.
        split = pd.concat([eligible.assign(prior=p+j*half2-i*half1,offset=j*half2-i*half1)
                           for i,j in product([-1,1],repeat=2)],ignore_index=True)
        designs = {
            "mean":eligible.assign(prior=p,observed_enc=y),
            "same":split.assign(observed_enc=split[f"{train}_target"]-split.offset),
            "different":split.assign(observed_enc=split[f"{train}_target"]+split.offset)}
        for design,training in designs.items():
            r = eligible[KEY].copy()
            r["zero"] = outcome.abs()
            for name,local in [("rna",False),("combined",True)]:
                w = rolling_coefficients(training,test_genes,20,local)
                estimate = p*eligible.gene.map(w.rna)+eligible.local_pred_enc*eligible.gene.map(w.local)
                r[name] = (estimate-outcome).abs()
                fit_rows.extend(w.rename_axis("gene").reset_index().assign(
                    training=train,design=design,rule=name).to_dict("records"))
            gene = gene_mean(r)
            genewise.extend(gene.rename_axis("gene").reset_index().assign(training=train,design=design).to_dict("records"))
            results.append([train,test,design,len(test_genes),len(contrasts),gene.zero.mean(),gene.rna.mean(),
                            gene.combined.mean(),*summarize(gene.combined-gene.rna),*summarize(gene.rna-gene.zero)])
            blocks=[]
            for step,scored in eligible.groupby("step"):
                # The earlier, shared and final ages are step-1, step, step+1.
                fit = training[training.step.sub(step).abs()>2]
                genes = sorted(scored.gene.unique())
                minimum = min(fit.loc[fit.gene.ne(g),"gene"].nunique() for g in genes)
                assert minimum >= 2
                holdout_log.append([train,design,step,",".join(map(str,sorted(fit.step.unique()))),
                                    minimum,len(genes),len(scored[KEY].drop_duplicates())])
                errors = scored[KEY].copy()
                errors["zero"] = scored[f"{test}_target"].abs()
                for name,local in [("rna",False),("combined",True)]:
                    w=rolling_coefficients(fit,genes,20,local)
                    pred=scored[f"{train}_prior"]*scored.gene.map(w.rna)+scored.local_pred_enc*scored.gene.map(w.local)
                    errors[name]=(pred-scored[f"{test}_target"]).abs()
                blocks.append(errors)
            held=gene_mean(pd.concat(blocks))
            holdout_designs.extend(held.rename_axis("gene").reset_index().assign(
                training=train,design=design).to_dict("records"))
    by_gene=pd.DataFrame(genewise)
    by_gene.to_csv(OUT/"shared_age_gene_errors.tsv",sep="\t",index=False)
    pd.DataFrame(fit_rows).to_csv(OUT/"shared_age_weights.tsv",sep="\t",index=False)
    summary=pd.DataFrame(results,columns="training scoring design genes contrasts zero rna combined cpg_delta cpg_low cpg_high rna_vs_zero rna_low rna_high".split())
    summary.to_csv(OUT/"shared_age_scores.tsv",sep="\t",index=False)
    paired=[]
    for series,g in by_gene.groupby("training"):
        for rule in ["rna","combined"]:
            wide=g.pivot(index="gene",columns="design",values=rule)
            paired.append([series,rule,len(wide),*summarize(wide.different-wide.same)])
    pd.DataFrame(paired,columns="training rule genes different_minus_same low high".split()).to_csv(
        OUT/"shared_age_paired.tsv",sep="\t",index=False)
    held=pd.DataFrame(holdout_designs)
    held.to_csv(OUT/"shared_age_disjoint_gene_errors.tsv",sep="\t",index=False)
    pd.DataFrame(holdout_log,columns="series design test_step training_steps min_training_genes scored_genes contrasts".split()).to_csv(
        OUT/"shared_age_disjoint_folds.tsv",sep="\t",index=False)
    checks=[]
    dates=pd.read_table(SRC/"cpg_discovery_depth_matched_pairs.tsv").set_index("fid")
    past=eligible.fid.map(dates["last"]) < 10.5+eligible.step-1
    for series,test in [SERIES,SERIES[::-1]]:
        # Sensitivity: score fixed full-panel coefficients only where calibration ended before all three RNA ages.
        coef=pd.DataFrame(fit_rows).query('training==@series and design=="different"')
        sub=eligible[past]
        late=sub[KEY].copy()
        for name in ["rna","combined"]:
            w=coef[coef.rule==name].set_index("gene")
            pred=sub[f"{series}_prior"]*sub.gene.map(w.rna)+sub.local_pred_enc*sub.gene.map(w.local)
            late[name]=(pred-sub[f"{test}_target"]).abs()
        late=gene_mean(late)
        checks.append([series,"earlier calibration, combined minus RNA",len(late),len(sub[KEY].drop_duplicates()),
                       *summarize(late.combined-late.rna)])
        group=held[held.training==series]
        scores=group.pivot(index="gene",columns="design",values="rna")
        other=group[group.design=="different"]
        checks.extend([[series,k,len(scores),len(contrasts),*summarize(x)] for k,x in [
            ("disjoint ages, RNA different minus same",scores.different-scores.same),
            ("disjoint ages, combined minus RNA at different specimens",other.combined-other.rna),
            ("disjoint ages, RNA different minus zero",other.rna-other.zero)]])
    sensitivity=pd.DataFrame(checks,columns="training test genes contrasts delta low high".split())
    sensitivity.to_csv(OUT/"shared_age_sensitivity.tsv",sep="\t",index=False)
    print(summary.round(3).to_string(index=False))
    print(sensitivity.round(3).to_string(index=False))


if __name__=="__main__":
    main()
