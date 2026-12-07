"""Fit fixed Frmd4a comparisons while holding out entire ages or regions."""
import numpy as np
import pandas as pd
from all_switches_rna_catalogue import DEST,write_table

def main():
    pairs=pd.read_table(DEST/"daily_cross_chromosome_control_feature_pairs.tsv")
    site,=pairs.query("gene=='Frmd4a' and feature=='single' and positions=='4406974'").itertuples()
    m=pd.read_table(DEST/"rna_manifest.tsv").query("assay=='polyA plus RNA-seq'")
    m=m[m.stage.str.startswith("embryonic")]
    tissue=["forebrain","midbrain","hindbrain"]
    m=m[m.tissue.isin(tissue)].copy()
    m["age"]=m.stage.str.split().str[1].astype(float)
    m["rna_flag"]=m.experiment_flags.notna()|m.portal_export_error.notna()|m.portal_export_not_compliant.notna()|m.portal_export_warning.notna()
    j=pd.concat([pd.read_table(DEST/f) for f in
                 ["cassette_junction_specimens.tsv.gz","additional_complete_junction_specimens.tsv.gz"]])
    j=j[j.event.eq(site.event)].drop_duplicates()
    assert j.biosample.is_unique
    j["left_n"]=j.left_inclusion+j.skipping
    j["right_n"]=j.right_inclusion+j.skipping
    j["left"]=100*j.left_inclusion/j.left_n
    j["right"]=100*j.right_inclusion/j.right_n
    j["psi"]=(j.left+j.right)/2
    methyl=pd.read_table(DEST/"frmd4a_exact_cpg_specimens.tsv").rename(columns={"pct":"local"})
    f=pd.read_table(DEST/"daily_frozen_cpg_specimens.tsv.gz")
    control=f[f.fid.eq(site.fid_other)].copy()
    assert site.signs_other=="-1"
    control["control"]=100-control["mean"]
    markers=pd.read_table(DEST/"dtu_cell_state_markers.tsv").pivot(index="biosample",columns="symbol",values="tpm")
    marker=np.log2(1+markers)
    marker["state"]=marker[["Dcx","Tubb3","Neurod2","Rbfox3"]].mean(axis=1)-marker[["Eomes","Nes","Pax6","Sox2"]].mean(axis=1)
    d=m.merge(j,on="biosample",validate="one_to_one").merge(methyl,on=["biosample","age","tissue"],validate="one_to_one")
    d=d.merge(control[["biosample","tissue","age","control","flags"]],on=["biosample","age","tissue"],validate="one_to_one").join(marker.state,on="biosample")
    d=d.query("depth>=5 and left_n>=20 and right_n>=20 and state==state").copy()
    d["flagged"]=d.rna_flag|d["flags"].notna()
    d["age_center"]=d.age-13.5
    d["age_squared"]=d.age_center**2
    for t in tissue[1:]:d[t]=d.tissue.eq(t).astype(int)
    assert d.biosample.is_unique and len(d)>15
    write_table(d[["biosample","tissue","age","flagged","left_n","right_n","left","right","psi","depth","local","control","state"]],"frmd4a_prediction_specimens.tsv")
    predictions=[]
    for subset,data in [("all",d),("clean",d[~d.flagged])]:
        for unit in ["age","tissue"]:
            for held,test in data.groupby(unit):
                train=data[data[unit].ne(held)]
                base=["age_center","age_squared","state"]
                if unit=="age":
                    if set(train.tissue)!=set(data.tissue):continue
                    base+=sorted(data.tissue.unique())[1:]
                    for t in base[3:]:
                        train=train.assign(**{t:train.tissue.eq(t).astype(int)})
                        test=test.assign(**{t:test.tissue.eq(t).astype(int)})
                for model,features in [("age_state",base),("control",base+["control"]),("local",base+["local"]),("both",base+["control","local"])]:
                    x=np.column_stack([np.ones(len(train)),train[features]])
                    if len(train)<=len(features)+1 or np.linalg.matrix_rank(x)!=x.shape[1]:continue
                    xt=np.column_stack([np.ones(len(test)),test[features]])
                    for y in ["psi","left","right"]:
                        pred=np.clip(xt@np.linalg.lstsq(x,train[y],rcond=None)[0],0,100)
                        predictions.extend(dict(subset=subset,unit=unit,held=held,model=model,endpoint=y,biosample=s,obs=o,pred=p)
                                 for s,o,p in zip(test.biosample,test[y],pred))
    pred=pd.DataFrame(predictions)
    write_table(pred,"frmd4a_blocked_predictions.tsv")
    pred["ae"]=(pred.obs-pred.pred).abs()
    # Compare identical specimen/fold sets for all four models.
    by=["subset","unit","endpoint","biosample"]
    pred=pred[pred.groupby(by).model.transform("nunique").eq(4)]
    fold=pred.groupby(["subset","unit","endpoint","model","held"],as_index=False).agg(mae=("ae","mean"),n=("ae","size"))
    write_table(fold,"frmd4a_prediction_folds.tsv")
    write_table(fold.groupby(["subset","unit","endpoint","model"],as_index=False).agg(fold_mean_MAE=("mae","mean"),n_folds=("mae","size"),n_samples=("n","sum")),"frmd4a_prediction_summary.tsv")

if __name__=="__main__":main()
