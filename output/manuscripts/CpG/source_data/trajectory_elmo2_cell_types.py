"""Evaluate the same cassette in SRRM4-deficient brain and sorted E15.5 neural populations."""
from pathlib import Path
import sys
import pandas as pd
R=Path(__file__).resolve().parent
A=R.parent
sys.path.insert(0,str(A))
from all_developmental_junctions import query,PREV
def main():
    key=pd.read_table(A/'all_switches_dec01/cpg_discovery_depth_matched_pairs.tsv').query('fid==542').event.item()
    panel=pd.read_table(PREV/'annotated_events.tsv').query('event==@key')
    m=pd.read_table(A.parent/'microexon_paper/srrm4_run_manifest.tsv')
    # Aggregate sequencing runs within the biological replicates reported by the original study.
    cols=['left_inclusion','right_inclusion','skipping']
    raw=query(panel,set(m.rail_id)).merge(m,on='rail_id',validate='one_to_one')
    raw.to_csv(R/'trajectory_elmo2_srrm4_runs.tsv',sep='\t',index=False)
    z=raw.groupby(['tissue','genotype','rep'])[cols].sum().reset_index()
    for side in ['left','right']:
        den=z[side+'_inclusion']+z.skipping;z[side+'_depth']=den;z[side]=100*z[side+'_inclusion']/den
    z.to_csv(R/'trajectory_elmo2_srrm4_samples.tsv',sep='\t',index=False)
    print(z.to_string(index=False))
    sortedrna=pd.read_table(A/'all_switches_dec01/daily_sorted_and_tet3_rna_specimens.tsv.gz').query("event==@key and study=='SRP102347'").copy()
    for side in ['left','right']:
        den=sortedrna[side+'_inc']+sortedrna[side+'_skip'];sortedrna[side+'_canonical']=100*sortedrna[side+'_inc']/den
    sortedrna.to_csv(R/'trajectory_elmo2_sorted_rna.tsv',sep='\t',index=False)
    print(sortedrna.groupby('group')[['left_canonical','right_canonical','left','right']].mean())
    dyads=pd.read_table(A/'all_switches_dec01/daily_sorted_cortical_cpg_specimens.tsv.gz')
    dyads=dyads[dyads.mm10.isin([2165327488,2165327674,2165327694])]
    assert len(dyads)==12
    dyads.to_csv(R/'trajectory_elmo2_sorted_dna.tsv',sep='\t',index=False)
if __name__=='__main__':main()
