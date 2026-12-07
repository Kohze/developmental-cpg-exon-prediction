from pathlib import Path
import pandas as pd,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from dnmt3b_catalytic_switches import count_study
from all_switches_rna_catalogue import PREV
from endpoint_methylation import A
def main():
    pairs=pd.read_table(A/'cpg_discovery_depth_matched_pairs.tsv')
    events=pd.read_table(PREV/'annotated_events.tsv')
    panel=events[events.event.isin(pairs.event)].copy();assert panel.event.nunique()==pairs.event.nunique()
    meta=pd.read_table(HERE.parent/'magi1_g3bp2_external_anchor_samples.tsv.gz').query("cohort=='SRP110806'").drop_duplicates('rail_id')
    projects=pd.concat([pd.read_table(A/k) for k in ['junction_source_samples.tsv','additional_rna_source_manifest.tsv']])
    meta=meta[~meta.rail_id.isin(projects.rail_id)]
    assert meta.external_id.is_unique
    z=count_study('SRP110806',panel).merge(meta[['rail_id','stage','tissue']],on='rail_id',validate='many_to_one')
    z.to_csv(HERE/'external_all_stage_counts.tsv.gz',sep='\t',index=False)
    print(z[['tissue','stage','rail_id']].drop_duplicates().groupby(['tissue','stage']).size().unstack())
if __name__=='__main__':main()
