"""Transfer measurements from two regions to the third, with stage and locus controls."""
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parents[1]/'source_data'
SRC=OUT.parents[1]/'source_data'
KEY=['gene','event','discovery','fid','step']
REGIONS=['forebrain','hindbrain','midbrain']

def gene_average(df):
    a=df.groupby(['gene','event','fid','step','target'])[list(df.select_dtypes('number').columns.difference(['step','fid']))].mean()
    for level in (4,3,2,1):a=a.groupby(level=list(range(level))).mean()
    return a

def estimate(df,cols):
    matrix=df[KEY+['target']].copy()
    matrix['yy']=df.y**2
    for name in cols:
        matrix[name+'_xy']=df[name]*df.y
        matrix[name+'_xx']=df[name]**2
    genes=gene_average(matrix)
    picks=np.random.default_rng(20261208).integers(len(genes),size=(5000,len(genes)))
    def cosine(name):
        x=genes[[name+'_xy',name+'_xx','yy']].to_numpy()
        def metric(m):return m[...,0]/np.sqrt(m[...,1]*m[...,2])
        return metric(x.mean(0)),metric(x[picks].mean(1))
    vals={k:cosine(k) for k in cols}
    for name,(v,b) in list(vals.items()):
        if name!='local' and 'local' in vals:
            vals['local minus '+name]=(vals['local'][0]-v,vals['local'][1]-b)
    return [[k,len(genes),len(df[KEY].drop_duplicates()),len(df),v,*np.quantile(b,[.025,.975])] for k,(v,b) in vals.items()]

def main():
    a=pd.read_table(SRC/'trajectory_predictions.tsv.gz')
    b=pd.read_table(SRC/'external_trajectory_predictions.tsv.gz')
    k=KEY+['tissue']
    raw=a[k+['observed','local_pred','control_pred']].merge(b[k+['observed']],on=k,validate='one_to_one',suffixes=('_enc','_ext'))
    brain=raw[raw.tissue.isin(REGIONS)].copy()
    brain=brain[brain.groupby(KEY).tissue.transform('size')==3]
    samples=[]
    for target in REGIONS:
        donor=brain[brain.tissue!=target].groupby(KEY)[['observed_enc','local_pred','control_pred']].mean().reset_index()
        test=brain[brain.tissue==target][KEY+['observed_ext','local_pred']].rename(columns={'local_pred':'same_tissue'})
        samples.append(donor.merge(test,on=KEY,validate='one_to_one').assign(target=target))
    data=pd.concat(samples,ignore_index=True).rename(columns={'observed_enc':'donor_rna','observed_ext':'y','local_pred':'local','control_pred':'distant'})
    dates=pd.read_table(SRC/'cpg_discovery_depth_matched_pairs.tsv')[['fid','first','last']]
    data=data.merge(dates,on='fid',validate='many_to_one')
    start=10.5+data.step
    end=start+1
    different=(data.discovery!=data.target)
    disjoint=~(data['first'].eq(start)|data['first'].eq(end)|data['last'].eq(start)|data['last'].eq(end))
    data['disjoint_other_tissue']=different&disjoint
    data['calibrated_earlier']=different&(data['last']<start)
    # Average each other locus's predictor first so loci with many features do not dominate the clock.
    clock=data.groupby(['step','target','gene']).local.mean().rename('own').reset_index()
    clock['calendar']=(clock.groupby(['step','target']).own.transform('sum')-clock.own)/(clock.groupby(['step','target']).own.transform('size')-1)
    data=data.merge(clock[['step','target','gene','calendar']],on=['step','target','gene'],validate='many_to_one')
    # An out-of-date exposure for the same feature and held region; fixed observations in both comparisons.
    context=['gene','event','fid','discovery','target']
    g=data.groupby(context).local
    data['other_date']=(g.transform('sum')-data.local)/(g.transform('size')-1)
    results=[]
    for label,group,cols in [('all',data,['local','distant','donor_rna','same_tissue','calendar']),
                             ('separate endpoints and discovery tissue',data[data.disjoint_other_tissue],['local','distant','donor_rna']),
                             ('prior calibration in other tissue',data[data.calibrated_earlier],['local','distant','donor_rna']),
                             ('repeated features',data.dropna(subset=['other_date']),['local','other_date','distant']),
                             *[(t,data[data.target==t],['local','distant','donor_rna']) for t in REGIONS]]:
        group=group.dropna(subset=cols+['y'])
        results.extend([[label,*r] for r in estimate(group,cols)])
    data.to_csv(OUT/'brain_transfer_observations.tsv',sep='\t',index=False)
    pd.DataFrame(results,columns='subset comparison genes feature_intervals observations cosine low high'.split()).to_csv(OUT/'brain_transfer_tests.tsv',sep='\t',index=False)
if __name__=='__main__':main()
