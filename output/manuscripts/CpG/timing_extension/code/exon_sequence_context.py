"""Reproduce the retrospective orthology table and the matched-age Pitpnb comparison."""
from pathlib import Path

import pandas as pd


DATA = Path(__file__).resolve().parents[1] / "source_data"


def crosswalk():
    locked = DATA / "calendar_locked"
    distances = pd.read_table(locked / "selected_distances.tsv")
    panel = pd.read_table(locked / "early_rna_nominees.tsv").merge(
        distances.loc[distances.in_earlier_DNA_test, ["gene_id", "pos0", "distance_to_nearest_cassette_base"]],
        on="gene_id", validate="one_to_one",
    )
    scored = pd.read_table(locked / "calendar_gene_errors.tsv").query(
        "timing == 'lag' and training == 'past' and panel == 'stable'"
    )
    assert set(panel.gene_id) == set(scored.gene_id) and panel.event.is_unique
    panel = panel.rename(columns={"chrom":"mouse_chrom", "strand":"mouse_strand",
                                 "start":"mouse_start0", "end":"mouse_end", "pos0":"selected_cpg_pos0"})
    panel["mouse_start1"] = panel.mouse_start0 + 1
    keys = ["mouse_chrom", "mouse_strand", "mouse_start1", "mouse_end"]
    cols = ["gene", "gene_id", "event", *keys, "mouse_start0", "selected_cpg_pos0", "distance_to_nearest_cassette_base"]
    atlas = pd.read_table(DATA / "brain_atlas_cassette_sequences.tsv.gz")
    for species in ["mouse","human"]:
        seq = atlas[species+"_sequence"]
        assert seq.str.fullmatch("[ACGT]+").all()
        assert seq.str.len().eq(atlas[species+"_end"]-atlas[species+"_start1"]+1).all()
        atlas[species+"_internal_CpGs"] = seq.str.count("CG")
    atlas["concordant_brain_switch"] = (
        atlas.mouse_pattern.isin(["u","d"]) & atlas.mouse_pattern.eq(atlas.human_pattern)
        & atlas.mouse_q.lt(.05) & atlas.human_q.lt(.05)
    )
    atlas["both_exons_cpg_free"] = atlas.mouse_internal_CpGs.eq(0) & atlas.human_internal_CpGs.eq(0)
    matched = panel[cols].merge(atlas.drop(columns=["mouse_sequence","human_sequence"]), on=keys,
                                how="left", validate="one_to_one", indicator=True)
    matched["ortholog_match"] = matched.pop("_merge").eq("both")
    matched.to_csv(DATA / "earlier_dna_exon_crosswalk.tsv", sep="\t", index=False)
    concordant = matched.loc[matched.concordant_brain_switch.eq(True)]
    return len(panel), int(matched.ortholog_match.sum()), len(concordant), int(concordant.both_exons_cpg_free.sum())


def pitpnb():
    raw = pd.read_table(DATA / "pitpnb_e165_junction_counts.tsv")
    assert not raw.duplicated(["run","anchor"]).any() and raw.conflicting_reads.eq(0).all()
    assert raw.event.nunique()==1
    benchmark = pd.read_table(DATA / "shared_age_contrasts.tsv", usecols=["event","gene"])
    assert raw.event.iloc[0] in set(benchmark.loc[benchmark.gene.eq("Pitpnb"),"event"])
    rows = []
    for anchor, group in raw.groupby("anchor"):
        r = {"anchor_per_side_nt":anchor}
        for side in ["left","right"]:
            depth = group[side+"_inc"] + group.bypass
            fraction = 100 * group[side+"_inc"] / depth
            hepatic = fraction.loc[group.study.eq("GSE90047")]
            erythroid = fraction.loc[group.study.eq("GSE269127")]
            assert (len(hepatic),len(erythroid)) == (2,3) and depth.gt(0).all()
            r.update({side+"_DLK_positive_mean_pct":hepatic.mean(),side+"_proerythroblast_mean_pct":erythroid.mean(),
                      side+"_difference_pp":erythroid.mean()-hepatic.mean(),side+"_min_depth":int(depth.min())})
        rows.append(r)
    result = pd.DataFrame(rows)
    result.to_csv(DATA / "pitpnb_e165_group_comparison.tsv", sep="\t", index=False,float_format="%.8g")
    return result


if __name__=="__main__":
    print("Scored, matched, concordant, concordant and internally CpG-free:", *crosswalk())
    print(pitpnb().to_string(index=False))
