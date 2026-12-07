"""Evaluate identical frozen CpG predictors in complete hindbrain and midbrain courses."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
key = ['gene','event','fid','discovery','step']
members = pd.read_table(root/'trajectory_complete_stage_membership.tsv.gz')
members = members[members.groupby(key).tissue.transform('nunique').eq(2)]
values = []
vectors = []
for series, file in [('ENCODE','trajectory_predictions.tsv.gz'),('GSE100685','external_trajectory_predictions.tsv.gz')]:
    d = members.merge(pd.read_table(root/file),on=key+['tissue'],validate='one_to_one')
    assert len(d)==len(members)
    h,m = [d[d.tissue.eq(t)].set_index(key).sort_index() for t in ['hindbrain','midbrain']]
    assert h.index.equals(m.index)
    contrast = m[['observed','local_pred','control_pred']]-h[['observed','local_pred','control_pred']]
    vectors.append(contrast)
    for tissue,frame in [('hindbrain',h),('midbrain',m),('midbrain minus hindbrain',contrast)]:
        obs = frame.observed
        local = (frame.local_pred-obs).abs()
        for comp,loss in [('distant',(frame.control_pred-obs).abs()),('zero',obs.abs())]:
            s=(local-loss).groupby(['gene','step']).mean()
            values.append(s.rename((series,tissue,comp)))
# RNA-to-RNA reproducibility benchmark for the measured difference between tissues.
train,test = vectors
assert train.index.equals(test.index)
for col in ['local_pred','control_pred']:
    np.testing.assert_allclose(train[col],test[col])
oracle=(test.observed-train.observed).abs()
values.append((oracle-test.observed.abs()).groupby(['gene','step']).mean().rename(('GSE100685','midbrain minus hindbrain','ENCODE RNA minus zero')))
mat=pd.concat(values,axis=1).unstack('step')
assert mat.notna().all().all()
# Include whole-course means in the same simultaneous interval family.
whole=mat.T.groupby(level=[0,1,2]).mean().T
whole.columns=pd.MultiIndex.from_tuples([(*c,'all') for c in whole.columns])
mat=pd.concat([mat,whole],axis=1)
genes=len(mat)
w=np.random.default_rng(20261202).multinomial(genes,np.full(genes,1/genes),size=20000)/genes
x=mat.to_numpy()
mean=x.mean(0)
draws=w@x
se=draws.std(0,ddof=1)
assert (se>0).all()
q=np.quantile(np.max(np.abs((draws-mean)/se),axis=1),.95)
out=mat.columns.to_frame(index=False)
out.columns=['series','tissue','comparator','step']
out=out.assign(genes=genes,features=h.index.get_level_values('fid').nunique(),difference=mean,lower=mean-q*se,upper=mean+q*se)
out.to_csv(root/'trajectory_paired_brain_contrasts.tsv',sep='\t',index=False)
print(out[out.step.eq('all')].round(2).to_string(index=False))
print(out[(out.step.eq(6)) & out.comparator.eq('zero')].round(2).to_string(index=False))
# Locate the most divergent developmental interval using only ENCODE RNA per exon.
# Exon-level RNA outcomes repeat across features; collapse before ranking intervals.
for frame in vectors:
    assert frame.groupby(['gene','event','step'])['observed'].nunique().max()==1
enc=train.groupby(['gene','event','step']).mean().reset_index()
ext=test.groupby(['gene','event','step']).mean().reset_index()
assert enc.groupby('gene').event.nunique().eq(1).all()
peaks=enc.loc[enc.groupby('gene')['observed'].apply(lambda y:y.abs().idxmax())]
peaks=peaks.merge(ext[['gene','event','step','observed']],on=['gene','event','step'],suffixes=('_encode','_external'))
peaks.to_csv(root/'trajectory_paired_brain_peak_intervals.tsv',sep='\t',index=False)
for col in ['observed_encode','local_pred','control_pred']:
    v=peaks[col]; y=peaks.observed_external
    print(col,'direction',int((v*y>0).sum()),'MAE',round((v-y).abs().mean(),2))
print('zero MAE',round(peaks.observed_external.abs().mean(),2))
print(peaks.nlargest(5,'observed_external')[['gene','step','observed_encode','observed_external','local_pred']])
