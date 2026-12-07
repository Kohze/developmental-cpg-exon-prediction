"""Audit the ENCODE-defined dates against external junctions and gene-wide transcript ranks."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
timing=pd.read_table(root/'trajectory_exchange_matched_timing.tsv')
events=timing[['event','old','new','direction','t1','t2','day1','day2','gene']].drop_duplicates()
junctions=pd.read_table(root/'external_all_stage_counts.tsv.gz')
junctions=junctions[junctions[['left_total','right_total']].min(axis=1)>=20].copy()
junctions['usage']=50*(junctions.left_inc/junctions.left_total+junctions.right_inc/junctions.right_total)
matrix=pd.read_table(root/'trajectory_exchange_external_tpm.tsv')
idx=['gene','gsm']
matrix['top']=matrix.tpm==matrix.groupby(idx).tpm.transform('max')
leaders=matrix[matrix.top].copy()
leaders['tied']=leaders.duplicated(idx,keep=False)
rows=[]
for r in events.itertuples():
    gene=r.event.split('.')[0]
    tx=matrix[matrix.gene==gene]
    old,new=[x.split('.')[0] for x in [r.old,r.new]]
    for tissue,day in [(r.t1,r.day1),(r.t2,r.day2)]:
        row=dict(event=r.event,gene=r.gene,t1=r.t1,t2=r.t2,tissue=tissue,day=day,old=r.old,new=r.new)
        sub=leaders[(leaders.gene==gene)&(leaders.tissue==tissue)]
        jr=junctions[(junctions.event==r.event)&(junctions.tissue==tissue)]
        for label,offset,expected in [('before',-1,old),('after',0,new)]:
            stage=f'E{10+day+offset}.5'
            g=sub[sub.stage==stage]
            j=jr[jr.stage==stage]
            row[label+'_n']=g.gsm.nunique()
            row[label+'_observed']=','.join(sorted(g.transcript.unique()))
            row[label+'_concordant']=len(g)>0 and not g.tied.any() and g.transcript.eq(expected).all()
            row[label+'_junction_n']=j.sample_acc.nunique()
            row[label+'_junction_usage']=j.usage.mean()
        row['models_present']={old,new}<=set(tx.transcript)
        row['oriented_junction_change']=r.direction*(row['after_junction_usage']-row['before_junction_usage'])
        rows.append(row)
out=pd.DataFrame(rows)
out.to_csv(root/'trajectory_exchange_external_audit.tsv',sep='\t',index=False)
for n in [1,2]:
    records=[]
    for _,g in out.groupby(['event','old','new','t1','t2']):
        if g[['before_n','after_n']].min().min()<n:continue
        records.append([g.gene.iloc[0],g.models_present.all(),g[['before_concordant','after_concordant']].all().all()])
    print(n,records)
print(out[out.gene.isin(['Tecr','Sec22a'])].to_string(index=False))
# Scan the complete external daily record for the same ordered pair in both tissues.
from itertools import product
rows=[]
for r in events.itertuples():
    gene=r.event.split('.')[0]
    old,new=[x.split('.')[0] for x in [r.old,r.new]]
    for minimum in [1,2]:
        candidates=[]; coverage=[]
        for tissue in [r.t1,r.t2]:
            t=leaders[(leaders.gene==gene)&(leaders.tissue==tissue)]
            observed={}
            for day in range(7):
                g=t[t.stage==f'E{10+day}.5']
                if g.gsm.nunique()>=minimum:
                    observed[day]=g.transcript.iloc[0] if not g.tied.any() and g.transcript.nunique()==1 else 'discordant'
            days=[i for i in range(1,7) if observed.get(i-1)==old and observed.get(i)==new]
            candidates.append(days)
            coverage.append(sum(i-1 in observed and i in observed for i in range(1,7)))
        if min(coverage)==0:continue
        dates=list(product(*candidates))
        rows.append(dict(gene=r.gene,event=r.event,t1=r.t1,t2=r.t2,old=r.old,new=r.new,min_libraries=minimum,
                    t1_days=','.join(map(str,candidates[0])),t2_days=','.join(map(str,candidates[1])),
                    t1_assessed=coverage[0],t2_assessed=coverage[1],any_pair=bool(dates),
                    same_order=any(a<b for a,b in dates),exact=(r.day1,r.day2) in dates,
                    near_order=any(a<b and max(abs(a-r.day1),abs(b-r.day2))<=1 for a,b in dates)))
sensitivity=pd.DataFrame(rows)
sensitivity.to_csv(root/'trajectory_exchange_external_day_sensitivity.tsv',sep='\t',index=False)
print(sensitivity.groupby('min_libraries').agg(n=('gene','size'),any_pair=('any_pair','sum'),order=('same_order','sum'),near=('near_order','sum'),exact=('exact','sum')))
print(sensitivity[sensitivity.any_pair][['gene','t1','t2','min_libraries','t1_days','t2_days']])
