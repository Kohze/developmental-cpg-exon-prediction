"""Post hoc sensitivity within the cassette and 250 bp of each splice boundary."""
import argparse
import numpy as np
import pandas as pd
import forecast,calendar_refits
from nominate import OUT

def nominate():
    import sites
    dest=OUT/"proximal"
    dest.mkdir(exist_ok=True)
    genes=pd.read_table(OUT/"early_rna_nominees.tsv")
    # Keep dyads wholly inside cassette +/-250 bp and inside the flanking direct junction anchors.
    genes["gene_start0"]=np.maximum(genes.start-250,genes.left_anchor)
    genes["gene_end0"]=np.minimum(genes.end+250,genes.right_anchor)
    manifest=sites.dna_manifest()
    locked=sites.lock_sites(genes,manifest,flank=0)
    locked.to_csv(dest/"early_cpg_nominees.tsv",sep="\t",index=False)
    selected=sites.pair_sites(locked)
    selected.to_csv(dest/"early_disjoint_pairs.tsv",sep="\t",index=False)
    print("Proximal: RNA-nominated, any qualified CpG, matched CpG",len(genes),locked.pos0.notna().sum(),len(selected),flush=True)
    if selected.empty:
        raise ValueError("No exon-proximal site has an eligible distant partner.")
    data=sites.measure_sites(selected,manifest)
    data.to_csv(dest/"selected_site_measurements.tsv.gz",sep="\t",index=False)
    for r in selected.itertuples():
        early=data.loc[(data.gene_id==r.gene_id)&(data.tissue==r.discovery)].groupby("age").pct.mean()
        np.testing.assert_allclose(early[12.5]-early[11.5],r.delta)
def score():
    dest=OUT/"proximal"
    forecast.OUT=dest
    forecast.put=lambda df,name:df.to_csv(dest/name,sep="\t",index=False)
    forecast.summarize(forecast.predict(forecast.build()))
    calendar_refits.OUT=dest
    calendar_refits.put=forecast.put
    calendar_refits.main()

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--score-only",action="store_true",help="Use the deposited exon-proximal sites and specimen measurements.")
    if not parser.parse_args().score_only:
        nominate()
    score()
