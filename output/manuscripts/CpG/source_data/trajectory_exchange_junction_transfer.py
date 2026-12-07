"""Freeze an ENCODE junction threshold and ask whether two staggered transcript dates recur."""
from pathlib import Path
import numpy as np
import pandas as pd

def run(root, start_day=0):
    pairs=pd.read_table(root/'trajectory_exchange_rna_dates.tsv')
    fname=root/'trajectory_exchange_junction_specimens.tsv.gz'
    if not fname.exists():
        archive=root.parent/'all_switches_dec01'
        c=pd.concat([pd.read_table(archive/f) for f in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
        m=pd.read_table(archive/'rna_manifest.tsv').query("assay=='polyA plus RNA-seq'")
        c=c[c.event.isin(pairs.event)].merge(m[['biosample','stage','tissue']],on='biosample',validate='many_to_one')
        c['stage']=c.stage.str.extract(r'^embryonic (\d+\.5) days$')[0]
        c=c[c.stage.notna()].copy()
        c['stage']='E'+c.stage
        c=c.rename(columns={'left_inclusion':'left_inc','right_inclusion':'right_inc','biosample':'specimen'})
        e=pd.read_table(root/'external_all_stage_counts.tsv.gz')
        e=e[e.event.isin(pairs.event)&e.stage.str.startswith('E')].copy()
        assert e.left_skip.eq(e.right_skip).all()
        e=e.rename(columns={'sample_acc':'specimen','left_skip':'skipping'})
        raw=pd.concat([c.assign(series='ENCODE'),e.assign(series='GSE100685')])
        raw[['series','event','tissue','stage','specimen','left_inc','right_inc','skipping']].to_csv(fname,index=False,sep='\t',compression={'method':'gzip','mtime':0})
    c=pd.read_table(fname)
    assert not c.duplicated(['series','event','specimen']).any()
    for side in ['left','right']:
        den=c[side+'_inc']+c.skipping
        c[side]=(100*c[side+'_inc']/den).where(den>=20)
    c=c.dropna(subset=['left','right']).copy()
    c['mean']=(c.left+c.right)/2
    stage=[f'E{d}.5' for d in range(10,17)]
    rows=[]
    for minrep in [1,2]:
        tables={}
        for measure in ['mean','left','right']:
            g=c.groupby(['series','event','tissue','stage'])[measure].agg(['mean','count'])
            tables[measure]=g['mean'].where(g['count']>=minrep).unstack().reindex(columns=stage)
        for p in pairs[pairs.day1.gt(start_day)&pairs.day2.gt(start_day)].itertuples(index=False):
            for measure,table in tables.items():
                row=dict(p._asdict(),measure=measure,minrep=minrep)
                cutoff=np.nan
                for series,key in [('ENCODE','encode'),('GSE100685','external')]:
                    trajectories=[p.direction*table.loc[(series,p.event,t)].to_numpy()[start_day:day+1] if (series,p.event,t) in table.index else np.array([np.nan]) for t,day in [(p.t1,p.day1),(p.t2,p.day2)]]
                    ok=all(np.isfinite(v).all() for v in trajectories)
                    row[key+'_covered']=ok
                    if ok:
                        low=max(v[:-1].max() for v in trajectories)
                        high=min(v[-1] for v in trajectories)
                        row[key+'_low']=low;row[key+'_high']=high
                        row[key+'_feasible']=low<high
                        if key=='encode' and low<high:cutoff=(low+high)/2
                        if key=='external' and np.isfinite(cutoff):
                            row['transfers']=low<=cutoff<high
                        row[key+'_both_50']=low<=p.direction*50<high
                row['signed_frozen_threshold']=cutoff
                rows.append(row)
    out=pd.DataFrame(rows)
    filename='trajectory_exchange_junction_transfer.tsv' if start_day==0 else f'trajectory_exchange_junction_transfer_from_E{10+start_day}.5.tsv'
    out.to_csv(root/filename,sep='\t',index=False)
    for (n,measure),g in out.groupby(['minrep','measure']):
        both=g[g.encode_covered & g.external_covered]
        train=both[both.encode_feasible==True]
        print(n,measure,'total',len(g),'ENCODE complete',sum(g.encode_covered),'fit',sum(g.encode_feasible==True),'both',len(both),'both events',both.event.nunique(),'fit tested',len(train),'any overlap',sum(np.minimum(train.encode_high,train.external_high)>np.maximum(train.encode_low,train.external_low)),'transfer',sum(train.transfers==True),'external flexible',sum(both.external_feasible==True))
if __name__=='__main__':
    for start in [0,1]:run(Path(__file__).resolve().parent,start)
