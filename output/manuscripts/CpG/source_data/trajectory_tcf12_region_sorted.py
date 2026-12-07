"""Evaluate the nominated Tcf12 site and exon in separate E15.5 cortex studies."""
from trajectory_test import HERE,A
import pandas as pd
def main():
    key,=pd.read_table(A/'daily_one_discovery_per_event.tsv').query("gene=='Tcf12' and event.str.contains('71868998')",engine='python').event
    dna=pd.read_table(A/'daily_sorted_cortical_cpg_specimens.tsv.gz').query('mm10==9072156447').copy()
    dna['protected']=100*dna.m/(dna.m+dna.u)
    r=pd.read_table(A/'daily_sorted_and_tet3_rna_specimens.tsv.gz').query("event==@key and study=='SRP102347'").copy()
    for b in ['left','right']:
        den=r[b+'_inc']+r[b+'_skip']
        assert den.min()>=20
        r[b+'_canonical']=100*r[b+'_inc']/den
    r['inclusion']=(r.left_canonical+r.right_canonical)/2
    assert len(dna)==len(r)==4
    dna.to_csv(HERE/'trajectory_tcf12_region_sorted_dna.tsv',sep='\t',index=False)
    r.to_csv(HERE/'trajectory_tcf12_region_sorted_rna.tsv',sep='\t',index=False)
    print(r[['sample_title','inclusion']].to_string(index=False),dna.groupby('cell').protected.mean())
if __name__=='__main__':main()
