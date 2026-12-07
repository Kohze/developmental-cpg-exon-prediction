"""Evaluate frozen cis and cross-chromosome predictors across consecutive sampled stages."""
from pathlib import Path
from itertools import combinations
import sys
EXTERNAL = "--external" in sys.argv
PREFIX = "external_" if EXTERNAL else ""
import numpy as np
import pandas as pd
from endpoint_methylation import A,HERE

STAGES=[f'E{x}.5' for x in range(10,17)]+['P0']
def age(stage):
    if stage.startswith('embryonic'):return 'E'+stage.split()[1]
    return 'P0' if stage=='postnatal 0 days' else stage
def save(d,name):d.to_csv(HERE/(PREFIX+name+'.tsv'),sep='\t',index=False,float_format='%.7g')
def gene_average(d,cols):
    return d.groupby(['gene','event','tissue','step'])[cols].mean().groupby(['gene','event','tissue']).mean().groupby(['gene','event']).mean().groupby('gene').mean()
def contrast(x):
    rng=np.random.default_rng(62534);x=np.asarray(x);ci=np.quantile(rng.choice(x,(5000,len(x))).mean(axis=1),[.025,.975])
    return x.mean(),*ci
def prepare():
    pairs=pd.read_table(A/'cpg_discovery_depth_matched_pairs.tsv')
    sel=pd.read_table(A/'daily_one_discovery_per_event.tsv')
    pairs=pairs.merge(sel[['event','left_delta','right_delta']],on='event',validate='many_to_one')
    pairs['ytrain']=(pairs.left_delta+pairs.right_delta)/2
    if EXTERNAL:
        raw=pd.read_table(HERE/'external_all_stage_counts.tsv.gz')
        raw['experiment_flags']=np.nan
        for side in ['left','right']:
            den=raw[side+'_total'];raw[side]=(100*raw[side+'_inc']/den).where(den>=20)
        # Each held RNA endpoint is shared across discovery-assay labels; never pool its replicates twice.
        raw=raw.merge(pairs[['event','assay']].drop_duplicates(),on='event')
        raw['biosample']=raw.sample_acc
    else:
        raw=pd.concat([pd.read_table(A/f) for f in ['cassette_junction_specimens.tsv.gz','additional_complete_junction_specimens.tsv.gz']])
        raw=raw[raw.event.isin(pairs.event)].merge(pd.read_table(A/'rna_manifest.tsv')[['biosample','assay','tissue','stage','experiment_flags']],on='biosample',validate='many_to_one')
        raw['stage']=raw.stage.map(age)
        for side in ['left','right']:
            inc=raw[side+'_inclusion'];den=inc+raw.skipping
            raw[side]=(100*inc/den).where(den>=20)
    assert not raw.duplicated(['event','assay','biosample']).any()
    raw['usage']=raw[['left','right']].mean(axis=1,skipna=False)
    r=raw.groupby(['assay','tissue','event','stage']).agg(usage=('usage','mean'),nr=('usage','count'),rf=('experiment_flags',lambda x:x.notna().any()),lmin=('left','min'),lmax=('left','max'),rmin=('right','min'),rmax=('right','max'),left=('left','mean'),right=('right','mean')).reset_index().query('nr==2')
    early=pd.read_table(A/'daily_frozen_cpg_specimens.tsv.gz')
    early['stage']='E'+early.age.astype(str)
    later=pd.read_table(HERE/'later_methylation.tsv.gz');later['stage']=later.stage.map(age)
    dna=pd.concat([early,later])
    assert not dna.duplicated(['biosample','fid']).any()
    dna=dna.groupby(['fid','tissue','stage']).agg(m=('mean','mean'),n=('biosample','nunique'),df=('flags',lambda x:x.notna().any())).reset_index().query('n==2')
    stages=pairs.merge(r,on=['assay','event'])
    for name,f in [('local','fid'),('control','fid_other')]:
        stages=stages.merge(dna.rename(columns={'fid':f,'m':name,'df':name+'_flag'})[[f,'tissue','stage',name,name+'_flag']],on=[f,'tissue','stage'],validate='many_to_one')
        a=pairs[['fid',f,'discovery','first','last']].copy() if name=='control' else pairs[['fid','discovery','first','last']].copy()
        for when in ['first','last']:
            a['stage']='E'+a[when].astype(str)
            a=a.merge(dna.rename(columns={'fid':f,'tissue':'discovery','m':when+'val','df':when+'flag'})[[f,'discovery','stage',when+'val',when+'flag']],on=[f,'discovery','stage'],validate='many_to_one')
        a[name+'_den']=a.lastval-a.firstval
        assert a[name+'_den'].min()>=14.99
        a[name+'_trainflag']=a.firstflag|a.lastflag
        stages=stages.merge(a[['fid',name+'_den',name+'_trainflag']],on='fid',validate='many_to_one')
    stages['flag']=stages[['rf','local_flag','control_flag','local_trainflag','control_trainflag']].any(axis=1)
    save(stages.groupby(['stage','tissue']).agg(features=('fid','nunique'),genes=('gene','nunique')).reset_index(),'stage_support')
    case=stages[stages.gene.isin(['Clta','Elmo2'])].copy()
    save(case,'candidate_stages')
    stages=stages[stages.stage.isin(STAGES)&stages.tissue.ne(stages.discovery)].copy()
    stages['step']=stages.stage.map(STAGES.index)
    cols=['fid','tissue','step','usage','local','control','flag','lmin','lmax','rmin','rmax','left','right']
    nxt=stages[cols].copy();nxt.step-=1
    d=stages.merge(nxt,on=['fid','tissue','step'],suffixes=('','_b'),validate='one_to_one')
    d['observed']=d.usage_b-d.usage
    lg=d.left_b-d.left;rg=d.right_b-d.right
    d['strong']=(lg*rg>0)&(lg.abs()>=10)&(rg.abs()>=10)&(np.where(lg>0,d.lmin_b-d.lmax,d.lmin-d.lmax_b)>=5)&(np.where(rg>0,d.rmin_b-d.rmax,d.rmin-d.rmax_b)>=5)
    for m in ['local','control']:
        d[m+'_pred']=(d.ytrain*(d[m+'_b']-d[m])/d[m+'_den']).clip(-100,100)
        d[m+'_error']=(d[m+'_pred']-d.observed).abs()
    d['zero_error']=d.observed.abs();d['flagged']=d.flag|d.flag_b
    cols=['gene','event','fid','feature','discovery','tissue','step','observed','local_pred','control_pred','local_error','control_error','zero_error','flagged','strong']
    d[cols].to_csv(HERE/(PREFIX+'trajectory_predictions.tsv.gz'),sep='\t',index=False)
    return d[cols]
def timing(d):
    # Compare two non-discovery tissues only on the same calendar intervals.
    rows=[]
    def offsets(x,y,s):
        a=s[np.isclose(np.abs(x),np.max(np.abs(x)),rtol=0,atol=1e-8)]
        b=s[np.isclose(np.abs(y),np.max(np.abs(y)),rtol=0,atol=1e-8)]
        return (b[:,None]-a).flatten()
    for fid,g in d[d.step<6].groupby('fid'):
        if g.tissue.nunique()<2:continue
        for t1,t2 in combinations(sorted(g.tissue.unique()),2):
            h=g[g.tissue.eq(t1)].merge(g[g.tissue.eq(t2)],on='step',suffixes=('_a','_b')).sort_values('step')
            if len(h)<3:continue
            shifts={c:offsets(h[c+'_a'].values,h[c+'_b'].values,h.step.values) for c in ['observed','local_pred','control_pred']}
            if len(shifts['observed'])!=1 or shifts['observed'][0]==0:continue
            o=shifts['observed'][0]
            peaks=[h['observed_'+ab].abs().idxmax() for ab in ['a','b']]
            same_direction=np.sign(h.loc[peaks[0],'observed_a'])==np.sign(h.loc[peaks[1],'observed_b'])
            strong=same_direction and h.loc[peaks[0],'strong_a'] and h.loc[peaks[1],'strong_b']
            exact={}
            for name in ['local','control']:
                probs=[]
                for idx,ab in zip(peaks,['a','b']):
                    v=h[name+'_pred_'+ab]
                    peak=np.isclose(v.abs(),v.abs().max(),rtol=0,atol=1e-8)
                    hit=peak[h.index.get_loc(idx)] and np.sign(v.loc[idx])==np.sign(h.loc[idx,'observed_'+ab])
                    probs.append(hit/peak.sum())
                exact[name]=np.prod(probs)
            rows.append(dict(fid=fid,strong=strong,local_exact=exact['local'],control_exact=exact['control'],gene=g.gene.iloc[0],event=g.event.iloc[0],tissue=t1+' / '+t2,n=len(h),consecutive=np.diff(h.step).max()==1,rna_shift=o,local_match=np.mean(shifts['local_pred']==o),control_match=np.mean(shifts['control_pred']==o),flagged=h[['flagged_a','flagged_b']].any().any()))
    out=pd.DataFrame(rows);save(out,'trajectory_timing')
    return out
def main():
    d=prepare()
    cols=['local_error','control_error','zero_error']
    summaries=[]
    for group,v in [('all',d),('unflagged',d[~d.flagged]),('single',d[d.feature=='single']),('multisite',d[d.feature!='single'])]+[(STAGES[i]+' to '+STAGES[i+1],v) for i,v in d.groupby('step')]:
        g=gene_average(v,cols)
        for ref in ['control_error','zero_error']:
            est,lo,hi=contrast(g.local_error-g[ref])
            summaries.append(dict(group=group,baseline=ref,genes=len(g),rows=len(v),tissues=v.tissue.nunique(),effect=est,lo=lo,hi=hi,local=g.local_error.mean(),comparator=g[ref].mean()))
    save(pd.DataFrame(summaries),'trajectory_summary')
    t=timing(d)
    timing_rows=[]
    for group,v in [('all',t),('consecutive',t[t.consecutive]),('unflagged',t[~t.flagged]),('replicate_supported_same_direction',t[t.strong])]:
        if v.empty:continue
        g=v.groupby(['gene','event','tissue'])[['local_match','control_match','local_exact','control_exact']].mean().groupby(['gene','event']).mean().groupby('gene').mean()
        est,lo,hi=contrast(100*(g.local_match-g.control_match))
        timing_rows.append(dict(group=group,genes=len(g),pairs=len(v),local=100*g.local_match.mean(),control=100*g.control_match.mean(),effect=est,lo=lo,hi=hi,local_exact=100*g.local_exact.mean(),control_exact=100*g.control_exact.mean()))
    save(pd.DataFrame(timing_rows),'timing_summary')
    # Compare previous, synchronous and following daily intervals on identical response rows.
    base=d[d.step<6].copy()
    for offset in [-1,1]:
        other=d.loc[d.step<6,['fid','tissue','step','local_pred','control_pred']].copy()
        other.step-=offset;other=other.rename(columns={x:x+str(offset) for x in ['local_pred','control_pred']})
        base=base.merge(other,on=['fid','tissue','step'],validate='one_to_one')
    res=[]
    for off in [-1,0,1]:
        b=base.copy()
        for name in ['local','control']:b[name+'_error']=(b[name+'_pred'+(str(off) if off else '')]-b.observed).abs()
        g=gene_average(b,cols);v,lo,hi=contrast(g.local_error-g.control_error)
        res.append(dict(offset=off,genes=len(g),rows=len(b),local=g.local_error.mean(),control=g.control_error.mean(),effect=v,lo=lo,hi=hi))
    save(pd.DataFrame(res),'daily_lags')
    print(pd.DataFrame(summaries).to_string(index=False),pd.DataFrame(timing_rows).to_string(index=False),pd.DataFrame(res).to_string(index=False),sep='\n')
if __name__=='__main__':main()
