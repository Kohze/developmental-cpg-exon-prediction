"""Use fixed ENCODE features to predict continuous exon changes in separate RNA libraries."""
import numpy as np
import pandas as pd
from all_switches_rna_catalogue import DEST,OUT,PREV,write_table
from dnmt3b_catalytic_switches import count_study

def main(depth_matched=False):
    pairs=pd.read_table(DEST/("cpg_discovery_depth_matched_pairs.tsv" if depth_matched else "daily_cross_chromosome_control_feature_pairs.tsv"))
    suffix="_depth_matched" if depth_matched else ""
    meta=pd.read_table(OUT/"magi1_g3bp2_external_anchor_samples.tsv.gz").query("cohort=='SRP110806'").drop_duplicates("rail_id")
    meta=meta[meta.stage.isin(["E12.5","E13.5"]) & meta.tissue.isin(["forebrain","hindbrain","midbrain","liver"])]
    source=pd.concat([pd.read_table(DEST/f) for f in ["junction_source_samples.tsv","additional_rna_source_manifest.tsv"]])
    assert len(meta)==16 and meta.external_id.is_unique and not meta.rail_id.isin(source.rail_id).any()
    panel=pd.read_table(PREV/"annotated_events.tsv")
    panel=panel[panel.event.isin(pairs.event)]
    assert len(panel)==pairs.event.nunique()
    raw=DEST/"cpg_external_12_13_junctions.tsv.gz"
    if not raw.exists():
        counts=count_study("SRP110806",panel)
        obs=counts.merge(meta[["rail_id","external_id","tissue","stage"]],on="rail_id",validate="many_to_one")
        write_table(obs,raw.name)
    obs=pd.read_table(raw)
    obs=obs[obs.event.isin(panel.event)]
    assert len(obs)==len(panel)*16
    for edge in ["left","right"]:
        obs[edge]=100*obs[edge+"_inc"]/obs[edge+"_total"].replace(0,np.nan)
    obs=obs[(obs.left_total>=20)&(obs.right_total>=20)]
    iv=obs.groupby(["event","tissue","stage"]).agg(n=("rail_id","nunique"),left=("left","mean"),right=("right","mean")).reset_index().query("n==2")
    a,b=[iv[iv.stage.eq(s)] for s in ["E12.5","E13.5"]]
    ext=a.merge(b,on=["event","tissue"],suffixes=("_a","_b"),validate="one_to_one")
    ext["observed"]=((ext.left_b-ext.left_a)+(ext.right_b-ext.right_a))/2
    stages=pd.read_table(DEST/"daily_frozen_cpg_specimens.tsv.gz").groupby(["fid","tissue","age"],as_index=False).agg(
        pct=("mean","mean"),n=("biosample","nunique"),flag=("flags",lambda x:x.notna().any())).query("n==2")
    dna=stages.rename(columns={"age":"first","pct":"a","flag":"flag_a"}).drop(columns="n")
    dna["last"]=dna["first"]+1
    dna=dna.merge(stages.rename(columns={"age":"last","pct":"b","flag":"flag_b"}),on=["fid","tissue","last"],validate="one_to_one")
    dna["dna_delta"]=dna.b-dna.a
    trained=pd.read_table(DEST/"daily_one_discovery_per_event.tsv").set_index("event")
    z=pairs.merge(ext[["event","tissue","observed"]],on="event")
    z=z[z.discovery.ne(z.tissue)].copy()
    z["discovery_rna"]=z.event.map((trained.left_delta+trained.right_delta)/2)
    for f,model in [("fid","local"),("fid_other","control")]:
        for use in ["train","test"]:
            join=z[[f,"discovery" if use=="train" else "tissue","first","last"]].copy()
            join.columns=["fid","tissue","first","last"]
            if use=="test":join["first"],join["last"]=12.5,13.5
            tmp=join.merge(dna[["fid","tissue","first","last","dna_delta","flag_a","flag_b"]],on=["fid","tissue","first","last"],how="left",validate="many_to_one")
            z[model+"_"+use]=tmp.dna_delta.to_numpy()
            z[model+"_"+use+"_flag"]=(tmp.flag_a.eq(True)|tmp.flag_b.eq(True)).to_numpy()
        z[model+"_pred"]=np.clip(z.discovery_rna*z[model+"_test"]/z[model+"_train"],-100,100)
    z=z.dropna(subset=["local_pred","control_pred"])
    assert z.local_train.min()>=14.99 and z.control_train.min()>=14.99
    z["flagged"]=z.filter(regex="_flag$").any(axis=1)
    z["zero_pred"]=0
    for model in ["local","control","zero"]:z[model+"_error"]=(z[model+"_pred"]-z.observed).abs()
    write_table(z,"cpg_external_12_13_predictions"+suffix+".tsv.gz")
    rows=[]
    rng=np.random.default_rng(9071)
    for label,v in [("all",z),("brain",z[z.tissue.ne("liver")]),("liver",z[z.tissue.eq("liver")]),("unflagged",z[~z.flagged])]:
        for feat,data in [("all",v),*list(v.groupby("feature"))]:
            cols=["local_error","control_error","zero_error"]
            # Equal weight per gene, then per event, held tissue and feature.
            g=data.groupby(["gene","event","tissue"])[cols].mean().groupby(["gene","event"]).mean().groupby("gene").mean()
            diff=g.local_error-g.control_error
            boot=rng.choice(diff.to_numpy(),(5000,len(diff)),replace=True).mean(axis=1)
            zero_diff=g.local_error-g.zero_error
            zero_boot=rng.choice(zero_diff.to_numpy(),(5000,len(g)),replace=True).mean(axis=1)
            rows.append(dict(subset=label,feature=feat,genes=len(g),rows=len(data),local_MAE=g.local_error.mean(),
                      control_MAE=g.control_error.mean(),zero_MAE=g.zero_error.mean(),local_minus_control=diff.mean(),
                      lo=np.quantile(boot,.025),hi=np.quantile(boot,.975),local_minus_zero=zero_diff.mean(),
                      zero_lo=np.quantile(zero_boot,.025),zero_hi=np.quantile(zero_boot,.975)))
    write_table(pd.DataFrame(rows),"cpg_external_12_13_summary"+suffix+".tsv")

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--depth-matched",action="store_true")
    main(parser.parse_args().depth_matched)
