"""Audit the Elmo2 peak after varying read-end, alignment- and base-quality requirements."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import os,re,subprocess
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
SITES=[165327488,165327674,165327694]
RULES={'strict':(30,20,5),'include_ends':(30,20,0),'include_low_baseq':(30,0,5),'include_low_mapq':(0,20,5),'relaxed':(0,0,0)}

def counts(row):
    cache=ROOT/'elmo2_alignment_slices' if ROOT.name=='source_data' else ROOT.parent/'elmo2_phasing_cache'
    bam=cache/(row.bam+'.bam')
    cmd=['samtools','view',str(bam)]
    if os.name=='nt':cmd=['wsl','-d','Ubuntu','--','samtools','view','/mnt/'+bam.drive[0].lower()+bam.as_posix()[2:]]
    text=subprocess.run(cmd,capture_output=True,check=True,timeout=60).stdout.decode()
    calls=defaultdict(dict)
    for line in text.splitlines():
        v=line.split('\t');flag=int(v[1])
        if flag&0xf04 or v[2]!='chr2':continue
        assert not flag&1
        tags={z[:2]:z[5:] for z in v[11:]};strand=tags.get('XB')
        if strand not in ('C','G'):continue
        pos=int(v[3])-1;q=0
        for n,op in re.findall(r'(\d+)([MIDNSHP=X])',v[5]):
            n=int(n)
            if op in 'M=X':
                for i,site in enumerate(SITES):
                    target=site+(strand=='G');j=q+target-pos
                    if not pos<=target<pos+n:continue
                    bases='CT' if strand=='C' else 'GA'
                    if v[9][j] not in bases:continue
                    state=int(v[9][j]==bases[0]);qual=ord(v[10][j])-33
                    for rule,(mq,bq,trim) in RULES.items():
                        if int(v[4])<mq or qual<bq or not trim<=j<len(v[9])-trim:continue
                        key=(rule,i,tags.get('RG',''),v[0])
                        prior=calls[key].get('state',state)
                        calls[key]['state']=state if prior==state else None
            if op in 'MIS=X':q+=n
            if op in 'MDN=X':pos+=n
    rows=[]
    for rule in RULES:
        for i,site in enumerate('ABC'):
            states=[v['state'] for k,v in calls.items() if k[:2]==(rule,i) and v['state'] is not None]
            rows.append(dict(tissue=row.tissue,age=row.age,biosample=row.biosample,bam=row.bam,rule=rule,site=site,depth=len(states),protected=sum(states),pct=100*np.mean(states)))
    return rows

def run():
    manifest=pd.read_table(ROOT/'trajectory_elmo2_fragment_manifest.tsv')
    samples=manifest[manifest.tissue.isin(['forebrain','midbrain'])]
    data=pd.DataFrame([v for row in samples.itertuples() for v in counts(row)])
    check=data[data.rule=='strict'].merge(pd.read_table(ROOT/'trajectory_elmo2_fragment_counts.tsv'),left_on=['biosample','site'],right_on=['biosample','sites'],validate='one_to_one')
    assert len(check)==72 and check.depth.eq(check.n).all() and check.protected.eq(check.s1).all()
    data.to_csv(ROOT/'trajectory_elmo2_bam_filter_counts.tsv',sep='\t',index=False)
    m=data.pivot(index=['rule','tissue','age','biosample'],columns='site',values='pct');m['AB']=(m.A+m.B)/2
    rows=[]
    for (rule,tissue),q in m.groupby(level=['rule','tissue']):
        for site in m.columns:
            v=[g.values for _,g in q[site].groupby(level='age')];assert len(v)==6 and all(len(z)==2 for z in v)
            j=0 if tissue=='forebrain' else 1
            def margin(vals):
                delta=-np.diff(vals);return delta[j]-np.abs(np.delete(delta,j)).max()
            rows.append(dict(rule=rule,tissue=tissue,site=site,margin=margin(np.mean(v,axis=1)),hits=sum(margin(z)>1e-8 for z in product(*v))))
    out=pd.DataFrame(rows);out.to_csv(ROOT/'trajectory_elmo2_bam_filter_peaks.tsv',sep='\t',index=False)
    print(out[out.site=='AB'].round(2).to_string(index=False))
if __name__=='__main__':run()
