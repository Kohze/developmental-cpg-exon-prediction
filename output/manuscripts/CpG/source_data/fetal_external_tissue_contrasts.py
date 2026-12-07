"""Compare fetal liver and forebrain C2 share in three RNA studies by age."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
src = root if (root / "lead_dlk1_specimens.tsv").exists() else root.parents[2] / "output/manuscripts/Dlk1/source_data"
enc = pd.concat([pd.read_table(src / f) for f in ["lead_dlk1_specimens.tsv", "lead_dlk1_low_depth.tsv"]])
ext = pd.read_table(src / "fetal_temporal_external_counts.tsv")
ext = ext[ext.stage.str.startswith("E")].copy()
ext["age"] = ext.stage.str[1:].astype(float)
organ = pd.read_table(src / "fetal_terminal_external_samples.tsv").query("phase=='embryo'").rename(columns={"day":"age_days"})
organ["age"] = organ.age_days
data = pd.concat([enc.assign(study="ENCODE"),ext.assign(study="SRP110806"),organ.assign(study="ERP108893")])
data = data[data.tissue.isin(["liver","forebrain"])].copy()
data["reads"] = data.C + data.C2
data["share"] = 100 * data.C2 / data.reads
rows = []
for (study,age), group in data.groupby(["study","age"]):
    if group.tissue.nunique() != 2:
        continue
    for cutoff in [1,20]:
        tissues = {}
        for tissue in ["liver","forebrain"]:
            tissue_data = group[group.tissue.eq(tissue)]
            keep = tissue_data[tissue_data.reads.ge(cutoff)]
            tissues[tissue] = keep
        liver, brain = tissues.values()
        row = dict(study=study, age=age, min_reads=cutoff, liver_n=len(liver), forebrain_n=len(brain))
        if min(len(liver), len(brain)) >= 2:
            row.update(difference=liver.share.mean()-brain.share.mean(),
                       min_pair=liver.share.min()-brain.share.max(),max_pair=liver.share.max()-brain.share.min(),
                       pooled_difference=100*(liver.C2.sum()/liver.reads.sum()-brain.C2.sum()/brain.reads.sum()))
        rows.append(row)
out=pd.DataFrame(rows)
out.to_csv(root / "fetal_external_tissue_contrasts.tsv", sep="\t", index=False)
print(out.query("min_reads==1").round(2).to_string(index=False))
