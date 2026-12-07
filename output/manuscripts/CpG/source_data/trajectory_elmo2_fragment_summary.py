"""Summarize within-specimen joint protection and the exon-program amplitude benchmark."""
import struct
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from trajectory_elmo2_fragments import R,A
def main():
    m=pd.read_table(R/'trajectory_elmo2_fragment_manifest.tsv');sam=[]
    for row in m.itertuples():
        b=(A/'elmo2_phasing_cache'/(row.bam+'.bam')).read_bytes();off=8+struct.unpack_from('<i',b,4)[0]
        nref,=struct.unpack_from('<i',b,off);off+=4
        for _ in range(nref):off+=8+struct.unpack_from('<i',b,off)[0]
        flags=Counter();lengths=Counter()
        while off<len(b):
            n,=struct.unpack_from('<i',b,off);pos,binmqnl,fn,seq=struct.unpack_from('<iIIi',b,off+8)
            flags[bool((fn>>16)&1)]+=1;lengths[seq]+=1;off+=4+n
        sam.append(dict(bam=row.bam,single=flags[False],paired=flags[True],shortest=min(lengths),longest=max(lengths)))
    sam=pd.DataFrame(sam);sam.to_csv(R/'trajectory_elmo2_fragment_layout.tsv',sep='\t',index=False)
    print(sam[['single','paired']].sum(),sam[['shortest','longest']].agg(['min','max']))
    z=pd.read_table(R/'trajectory_elmo2_fragment_states.tsv',dtype={'pattern':str})
    z['BC']=z.pattern.str[1:];z=z[z.BC.isin(['00','01','10','11'])]
    x=z.pivot_table(index=['biosample','strand'],columns='BC',values='fragments',aggfunc='sum',fill_value=0)
    dist=np.ones(1);actual=0;expected=0
    for _,v in x.iterrows():
        n=v.sum();b=v['10']+v['11'];c=v['01']+v['11']
        dist=np.convolve(dist,hypergeom.pmf(np.arange(min(b,c)+1),n,b,c));actual+=v['11'];expected+=b*c/n
    assert np.isclose(dist.sum(),1)
    summary=pd.DataFrame([dict(fragments=x.sum().sum(),strata=len(x),joint_protected=actual,expected=expected,one_sided_conditional_p=dist[int(actual):].sum())])
    summary.to_csv(R/'trajectory_elmo2_fragment_association.tsv',sep='\t',index=False);print(summary)
    d=pd.read_table(R/'trajectory_rna_benchmark_canonical_intervals.tsv.gz').query("fid==542 and tissue in ['forebrain','midbrain'] and step>=1")
    ref=pd.read_table(R/'trajectory_elmo2_srrm4_reference.tsv')
    v=d.merge(ref.assign(step=ref.age-10.5),on=['step','tissue'])
    for k in ['median','local','distant','zero']:v[k+'_err']=(v[k]-v.target).abs()
    v.to_csv(R/'trajectory_elmo2_srrm4_predictions.tsv',sep='\t',index=False)
if __name__=='__main__':main()
