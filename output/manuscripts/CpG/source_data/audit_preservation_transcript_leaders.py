"""Check dominant transcripts in both tissues for each passing histone preservation contrast."""
import pandas as pd
from all_switches_rna_catalogue import DEST, ROOT, write_table


def main():
    tests=pd.read_table(DEST/"daily_preserved_rna_histone_tests_expanded.tsv.gz").query("candidate")
    keys=["event","gene","assay","tissue","discovery","first","last"]
    cols=["samples_a","samples_b","disc_samples_a","disc_samples_b"]
    pairs=tests[keys+cols].drop_duplicates()
    assert not pairs.duplicated(keys).any()
    source=pd.read_table(DEST/"rna_manifest.tsv").set_index(["assay","biosample"])
    need={}
    for r in pairs.itertuples():
        for col in cols:
            for sample in getattr(r,col).split(","):
                need.setdefault((r.assay,sample),set()).add(r.event.split(":")[0])
    ranks={}
    for key,genes in need.items():
        table=pd.read_table(ROOT/source.at[key,"relative_path"],usecols=["transcript_id","gene_id","expected_count","TPM","TPM_ci_lower_bound","TPM_ci_upper_bound"])
        for gene,x in table[table.gene_id.isin(genes)].groupby("gene_id"):
            x=x.sort_values(["TPM","transcript_id"],ascending=[False,True])
            top=x.iloc[0]; rest=x.iloc[1:]
            ranks[key+(gene,)]=(top.transcript_id, bool(len(rest) and top.TPM>rest.TPM.max() and x.expected_count.sum()>=20),
                                 top.TPM_ci_lower_bound-rest.TPM_ci_upper_bound.max())
    leaders=pd.read_table(DEST/"daily_all_switch_leader_exchanges.tsv").set_index(["event","assay","tissue","first"])
    records=[]
    for r in pairs.itertuples():
        out={c:getattr(r,c) for c in keys+cols}
        gene=r.event.split(":")[0]
        for prefix,label in [("","stable"),("disc_","switching")]:
            tx=[];good=[];gap=[]
            for age in ["a","b"]:
                calls=[ranks[r.assay,s,gene] for s in getattr(r,prefix+"samples_"+age).split(",")]
                assert len(calls)==2
                tx.append([v[0] for v in calls]);good.extend(v[1] for v in calls);gap.extend(v[2] for v in calls)
                out[label+"_leaders_"+age]=",".join(tx[-1])
            agreed=all(good) and all(len(set(group))==1 for group in tx)
            out[label+"_unchanged"]=agreed and tx[0][0]==tx[1][0]
            out[label+"_exchanged"]=agreed and tx[0][0]!=tx[1][0]
            out[label+"_min_tpm_interval_gap"]=min(gap)
        loc=(r.event,r.assay,r.discovery,r.first)
        ref=leaders.loc[loc]
        out["switching_exact_event_exchange"]=bool(ref.exact_leader)
        if ref.exact_leader:
            assert out["switching_exchanged"] and out["switching_leaders_a"].split(",")[0]==ref.old and out["switching_leaders_b"].split(",")[0]==ref.new
        out["stable_kept_switching_tissue_initial_leader"]=(out["stable_unchanged"] and out["stable_leaders_a"].split(",")[0]==out["switching_leaders_a"].split(",")[0])
        records.append(out)
    write_table(pd.DataFrame(records),"audited_histone_candidate_transcript_leaders.tsv")


if __name__=="__main__":
    main()
