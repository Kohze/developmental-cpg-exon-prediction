"""Separate promoter mixture from cassette usage within M21 start groups for Elmo2."""
from pathlib import Path
import gzip,re
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from trajectory_test import HERE,A,STAGES,age
def main():
    gid='ENSMUSG00000017670.16';L,S,E,H=165301991,165303665,165303701,165304899
    annot={}
    with gzip.open(HERE.parent/'heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz','rt',encoding='utf8') as f:
        for line in f:
            if gid not in line:continue
            fields=line.rstrip().split('\t')
            if fields[2]!='exon':continue
            tid=re.search('transcript_id "([^"]+)',fields[8])[1];annot.setdefault(tid,[]).append((int(fields[3])-1,int(fields[4])))
            assert fields[6]=='-'
    rows=[]
    for tid,ex in annot.items():
        ex.sort();edges={(a[1],b[0]) for a,b in zip(ex,ex[1:])}
        inc={(L,S),(E,H)}<=edges;skip=(L,H) in edges
        rows.append(dict(transcript_id=tid,tss=ex[-1][1]-1,route='inclusion' if inc else 'skipping' if skip else 'other'))
    design=pd.DataFrame(rows);design.to_csv(HERE/'trajectory_elmo2_start_annotation.tsv',sep='\t',index=False)
    m=pd.read_table(A/'rna_manifest.tsv');m['stage']=m.stage.map(age)
    m=m[(m.tissue.isin(['forebrain','midbrain','hindbrain']))&m.stage.isin(STAGES[1:7])&m.assay.eq('polyA plus RNA-seq')]
    def one(r):
        df=pd.read_table(HERE.parents[2]/r.relative_path,usecols=['transcript_id','gene_id','TPM'])
        q=df[df.gene_id==gid].merge(design,on='transcript_id',validate='one_to_one')
        assert len(q)==len(design)
        return q.assign(biosample=r.biosample,tissue=r.tissue,stage=r.stage)
    with ThreadPoolExecutor(5) as pool:d=pd.concat(pool.map(one,m.itertuples()))
    d.to_csv(HERE/'trajectory_elmo2_start_specimens.tsv',sep='\t',index=False)
    print(design.groupby(['tss','route']).size().to_string())
    records=[]
    for gap in [0,50,100,250]:
        z=d[d.route!='other'].copy();starts=np.sort(z.tss.unique());groups=dict(zip(starts,(np.diff(starts,prepend=starts[0])>gap).cumsum()));z['cluster']=z.tss.map(groups)
        q=z.groupby(['tissue','stage','biosample','cluster','route']).TPM.sum().unstack(fill_value=0)
        q['total']=q.sum(axis=1);q['incl']=q.inclusion
        # First normalize each library within informative isoforms, then average joint proportions across replicates.
        den=q.groupby(level=['tissue','stage','biosample']).total.transform('sum')
        joint=q[['total','incl']].div(den,axis=0).groupby(['tissue','stage','cluster']).mean()
        for t in z.tissue.unique():
            for ix in range(1,6):
                a,b=[joint.loc[(t,STAGES[i])] for i in [ix,ix+1]]
                pa=(a.incl/a.total.replace(0,np.nan));pb=(b.incl/b.total.replace(0,np.nan))
                # Assign a zero-weight group's undefined usage to its observed counterpart.
                pa,pb=pa.fillna(pb).fillna(0),pb.fillna(pa).fillna(0)
                within=100*((a.total+b.total)/2*(pb-pa)).sum();between=100*((pa+pb)/2*(b.total-a.total)).sum()
                change=100*(b.incl.sum()-a.incl.sum());assert abs(change-within-between)<1e-8
                records.append(dict(tissue=t,step=ix,gap=gap,clusters=len(starts) if gap==0 else len(set(groups.values())),observed_model=change,within=within,between=between))
    out=pd.DataFrame(records);out.to_csv(HERE/'trajectory_elmo2_start_decomposition.tsv',sep='\t',index=False)
    print(out.query("(tissue=='forebrain' and step==1) or (tissue=='midbrain' and step==2)").round(2).to_string(index=False))
if __name__=='__main__':main()
