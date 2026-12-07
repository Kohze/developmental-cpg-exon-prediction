"""Freeze gene ranks in ENCODE, then test both the signed predictor and magnitude-only controls."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from trajectory_test import HERE,gene_average,contrast

KEY=['gene','event','fid','tissue','step']
def score(x):
    x=x.copy()
    x['flipped_error']=(x.observed+x.local_pred).abs()
    x['sign_neutral_error']=(x.local_error+x.flipped_error)/2
    x['control_sign_gain']=((x.observed+x.control_pred).abs()-x.control_error)/2
    cols=['control_sign_gain','local_error','control_error','zero_error','sign_neutral_error']
    a=gene_average(x,cols)
    for k in ['control_error','zero_error','sign_neutral_error']:a[k.replace('_error','_gain')]=a[k]-a.local_error
    a['specific_sign_gain']=a.sign_neutral_gain-a.control_sign_gain
    a['weaker_gain']=a[['control_gain','zero_gain']].min(axis=1)
    a['intervals']=x.groupby('gene').step.nunique()
    a['tissues']=x.groupby('gene').tissue.nunique()
    return a
def main():
    en=pd.read_table(HERE/'trajectory_predictions.tsv.gz')
    ex=pd.read_table(HERE/'external_trajectory_predictions.tsv.gz')
    both=en.merge(ex[KEY],on=KEY,validate='one_to_one')
    ext_same=ex.merge(both[KEY],on=KEY,validate='one_to_one')
    assert set(ext_same.tissue)==set(ex.tissue)
    ranked=[];reports=[]
    for name,training,test in [('shared_tissues',both,ext_same),('disjoint_tissues',en[~en.tissue.isin(ex.tissue.unique())],ex)]:
        tr,te=score(training),score(test)
        # Eligibility uses coverage, without consulting the test RNA changes.
        v=tr.join(te,lsuffix='_train',rsuffix='_test',how='inner')
        v=v.query('intervals_train>=3 and intervals_test>=3')
        v=v.sort_values(['weaker_gain_train','gene'],ascending=[False,True]).copy()
        n=len(v);v['rank']=np.arange(1,n+1);v['selected']=v['rank']<=int(np.ceil(n/4))
        v['protocol']=name;ranked.append(v.reset_index())
        for label,g in [('panel',v),('top_quarter',v[v.selected]),('training_beats_both',v[v.weaker_gain_train>0])]:
            for baseline in ['control','zero','sign_neutral','specific_sign']:
                col=baseline+'_gain_test'
                eff,lo,hi=contrast(g[col])
                reports.append(dict(protocol=name,subset=label,baseline=baseline,genes=len(g),gain_pp=eff,lo=lo,hi=hi,
                    beats_both=int(g.weaker_gain_test.gt(0).sum()),rank_correlation=spearmanr(v.weaker_gain_train,v.weaker_gain_test).statistic))
    pd.concat(ranked).to_csv(HERE/'trajectory_gene_transfer_ranks.tsv',sep='\t',index=False)
    s=pd.DataFrame(reports);s.to_csv(HERE/'trajectory_gene_transfer_summary.tsv',sep='\t',index=False)
    print(s.round(3).to_string(index=False))
if __name__=='__main__':main()
