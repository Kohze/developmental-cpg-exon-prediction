"""Score paired tissue predictions for RNA changes with opposite signs in the same interval."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
KEY=['gene','event','fid','step']
CASE=['gene','event','step','tissue_a','tissue_b']
def main():
    enc=pd.read_table(ROOT/'trajectory_predictions.tsv.gz')
    ext=pd.read_table(ROOT/'external_trajectory_predictions.tsv.gz')
    d=enc.merge(ext,on=KEY+['tissue'],suffixes=('_e','_x'),validate='one_to_one')
    pairs=d.merge(d,on=KEY,suffixes=('_a','_b'))
    pairs=pairs[pairs.tissue_a<pairs.tissue_b].copy()
    pairs['screen']=np.minimum(abs(pairs.observed_e_a),abs(pairs.observed_e_b))
    pairs=pairs[(pairs.observed_e_a*pairs.observed_e_b<0)&(pairs.screen>=5)].copy()
    pairs['replicate_min']=np.minimum(pairs.observed_x_a*np.sign(pairs.observed_e_a),pairs.observed_x_b*np.sign(pairs.observed_e_b))
    pairs['any_flag']=pairs[['flagged_e_a','flagged_x_a','flagged_e_b','flagged_x_b']].any(axis=1)
    for name,key in [('local','local_pred_e'),('distant','control_pred_e')]:
        v=[pairs[key+'_'+s]*np.sign(pairs['observed_e_'+s]) for s in ['a','b']]
        pairs[name+'_min']=np.minimum(*v)
        pairs[name+'_both']=pairs[name+'_min']>1e-8
        pairs[name+'_external_both']=((pairs[key+'_a']*pairs.observed_x_a>1e-8)&(pairs[key+'_b']*pairs.observed_x_b>1e-8))
    pairs.to_csv(ROOT/'trajectory_opposed_tissues.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    rows=[]
    for threshold in [5,10]:
        for label,subset in [('all',pairs),('prenatal',pairs[pairs.step<6]),('unflagged',pairs[~pairs.any_flag])]:
            sub=subset[subset.screen>=threshold]
            for minimum in [None,0,5,10]:
                v=sub if minimum is None else sub[sub.replicate_min>1e-8] if minimum==0 else sub[sub.replicate_min>=minimum]
                case=v.groupby(CASE)[['local_both','distant_both','local_external_both','distant_external_both']].mean()
                case_by_gene=case.groupby(level='gene').mean()
                rows.append(dict(encode_min=threshold,quality=label,external_min=minimum if minimum is not None else -1,cases=len(case),genes=len(case_by_gene),features=len(v),local=case_by_gene.local_both.mean(),distant=case_by_gene.distant_both.mean(),external_local=case_by_gene.local_external_both.mean(),external_distant=case_by_gene.distant_external_both.mean()))
    out=pd.DataFrame(rows);out.to_csv(ROOT/'trajectory_opposed_summary.tsv',sep='\t',index=False)
    print(out[out.quality=='all'].round(3).to_string(index=False))
    print(pairs.query('replicate_min>=5 and local_min>=5')[CASE+['fid','feature_e_a','local_min','distant_min','replicate_min']].round(1).to_string(index=False))
if __name__=='__main__':main()
