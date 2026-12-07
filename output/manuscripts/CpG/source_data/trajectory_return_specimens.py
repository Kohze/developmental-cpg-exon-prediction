"""Report specimen sensitivity and measured methylation for directionally concordant returns."""
from itertools import product
import numpy as np
import pandas as pd
from trajectory_test import HERE,A,STAGES,age
def main():
    episodes=pd.read_table(HERE/'trajectory_return_episodes.tsv')
    features=pd.read_table(A/'cpg_discovery_depth_matched_pairs.tsv')
    out=[]
    for threshold in [5,7.5,10]:
        for tolerance in [5,10]:
            r=episodes[(episodes.discovery>=threshold)&(episodes.external>=threshold)&(episodes.external_gap<=tolerance)]
            for model in ['local','distant']:
                support=r[(r[model]>=threshold)&(r[model+'_gap']<=tolerance)]
                out.append(dict(threshold=threshold,tolerance=tolerance,model=model,eligible_profiles=len(r),eligible_events=len(r.drop_duplicates(['event','tissue'])),supported=len(support),genes=','.join(sorted(set(support.gene)))))
    pd.DataFrame(out).to_csv(HERE/'trajectory_return_thresholds.tsv',sep='\t',index=False)
    m=pd.read_table(A/'rna_manifest.tsv')
    enc=pd.concat([pd.read_table(A/f) for f in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
    enc=enc[enc.event.isin(episodes.event)].merge(m[['biosample','assay','tissue','stage']],on='biosample',validate='many_to_one')
    enc['stage']=enc.stage.map(age)
    ext=pd.read_table(HERE/'external_all_stage_counts.tsv.gz')
    early=pd.read_table(A/'daily_frozen_cpg_specimens.tsv.gz');early['stage']='E'+early.age.astype(str)
    later=pd.read_table(HERE/'later_methylation.tsv.gz');later['stage']=later.stage.map(age)
    dna=pd.concat([early,later])
    rows=[];stages=[]
    for r in episodes[(episodes.external>=5)&(episodes.external_gap<=10)&(episodes.local>=5)&(episodes.local_gap<=10)&(episodes.discovery>=5)].itertuples():
        f=features[features.fid==r.fid].iloc[0]
        assert f.feature=='single'
        for name,raw in [('ENCODE',enc),('External',ext),('Local CpG',dna),('Distant CpG',dna)]:
            if name in ['ENCODE','External']:
                q=raw[(raw.tissue==r.tissue)&(raw.event==r.event)].copy()
                if name=='ENCODE':q=q[q.assay==f.assay].copy()
                for side in ['left','right']:
                    inc=q[side+('_inclusion' if name=='ENCODE' else '_inc')]
                    den=inc+q.skipping if name=='ENCODE' else q[side+'_total']
                    q[side]=(100*inc/den).where(den>=20)
                q['value']=q[['left','right']].mean(axis=1,skipna=False)
                sign=r.direction
            else:
                local=name=='Local CpG';key=r.fid if local else f.fid_other
                q=raw[(raw.tissue==r.tissue)&(raw.fid==key)].copy()
                orientation=int(str(f.signs if local else f.signs_other))
                q['value']=q['mean'] if orientation==1 else 100-q['mean']
                sign=r.direction*int(f.rna_sign)*orientation
            for day,v in q[q.stage.isin(STAGES)].groupby('stage'):
                for rr in v.itertuples():stages.append(dict(fid=r.fid,gene=r.gene,tissue=r.tissue,source=name,stage=day,specimen=rr.biosample if hasattr(rr,'biosample') else rr.sample_acc,value=rr.value))
            sets=[q.loc[q.stage==STAGES[k],'value'].dropna().to_numpy() for k in [r.start,r.turn,r.stop]]
            assert all(len(s)==2 for s in sets)
            for x,y,z in product(*sets):
                rows.append(dict(fid=r.fid,gene=r.gene,tissue=r.tissue,start=STAGES[r.start],turn=STAGES[r.turn],stop=STAGES[r.stop],source=name,initial=x,intermediate=y,terminal=z,entry=sign*(y-x),recovery=sign*(y-z),gap=abs(z-x)))
    values=pd.DataFrame(rows);values.to_csv(HERE/'trajectory_return_specimen_choices.tsv',sep='\t',index=False)
    pd.DataFrame(stages).to_csv(HERE/'trajectory_return_specimen_series.tsv',sep='\t',index=False)
    print(values.groupby(['gene','source'])[['initial','intermediate','terminal','entry','recovery']].mean().round(1))
    print(values.assign(both=(values.entry>0)&(values.recovery>0)).groupby(['gene','source']).both.sum())
if __name__=='__main__':main()
