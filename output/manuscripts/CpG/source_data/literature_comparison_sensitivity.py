"""Sensitivity checks for the December literature comparison, using the released source tables."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
# Manuscript distributions carry the inputs for the corresponding paper.
if (root/"fn1_enah_molecule_phase_verified_counts.tsv").exists():
    rows=[]
    for day,stem in [(4,"fn1_enah_molecule_phase"),(10,"fn1_enah_molecule_phase_p10")]:
        counts=pd.read_table(root/(stem+"_verified_counts.tsv")).set_index("preparation")
        for threshold in [1,20]:
            counts_kept=counts[counts.sum(axis=1)>=threshold]
            proportions=counts_kept.div(counts_kept.sum(axis=1),axis=0)
            a,b,c,d=proportions.T.to_numpy()
            rows.append((day,threshold,len(d),100*d.mean(),100*((b+d)*(c+d)).mean()))
    muscle=pd.DataFrame(rows,columns=["day","min_reads","specimens","double_skip","marginal_product"])
    muscle.to_csv(root/"fn1_muscle_depth_audit.tsv",sep="\t",index=False)
    print(muscle.round(3))

if (root/"trajectory_prior_rna_rows.tsv.gz").exists():
    raw=pd.read_table(root/"trajectory_prior_rna_rows.tsv.gz")
    fits=pd.read_table(root/"trajectory_prior_rna_weights.tsv").query("training=='observed_enc'")
    raw["context"]=raw.pair.str.contains("liver").map({True:"brain-liver",False:"brain-brain"})
    common=raw.groupby("gene").context.nunique().loc[lambda t:t==2].index
    rows=[]
    for model in ["prior only","prior + local"]:
        d=raw[raw.gene.isin(common)].merge(fits[fits.model==model],on="gene",validate="many_to_one")
        d["error"]=(d.prior*d.rna_weight+d.local_pred_enc*d.cpg_weight-d.observed_ext).abs()
        keys=["context","gene","event","pair","step"]
        scores=d.groupby(keys).error.mean()
        for i in [4,3,2,1]:
            scores=scores.groupby(level=keys[:i]).mean()
        for key,value in scores.items():rows.append([len(common),key,model,value])
    cp=pd.DataFrame(rows,columns=["genes","context","model","external_mae"])
    cp.to_csv(root/"trajectory_shared_gene_context_audit.tsv",sep="\t",index=False)
    print(cp)

if (root/"fetal_liver_cls_full_chain_reads.tsv").exists():
    dlk=pd.read_table(root/"fetal_liver_cls_full_chain_reads.tsv")
    ont=dlk[dlk.platform.eq("ont-Crg")].read.str.split("/").str[0]
    pb=dlk[dlk.platform.eq("pacBioSII-Cshl")].read.str.split("/").str[:2].str.join("/")
    assert len(ont)==ont.nunique()==59 and len(pb)==pb.nunique()==53

