"""Score cumulative changes only on complete paths from a common baseline to the same end stage."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
def main():
    key=['gene','event','fid','tissue','step']
    enc=pd.read_table(ROOT/'trajectory_predictions.tsv.gz')
    ext=pd.read_table(ROOT/'external_trajectory_predictions.tsv.gz')
    d=enc.merge(ext,on=key,suffixes=('_e','_x'),validate='one_to_one')
    rows=[]
    for (gene,event,fid),g in d.groupby(['gene','event','fid']):
        for a,b in combinations(sorted(g.tissue.unique()),2):
            pair=g[g.tissue==a].merge(g[g.tissue==b],on='step',suffixes=('_a','_b')).set_index('step')
            for first,last in combinations(range(8),2):
                days=list(range(first,last))
                if not set(days)<=set(pair.index):continue
                q=pair.loc[days]
                z={k:q[k].sum() for k in ['observed_e_a','observed_e_b','observed_x_a','observed_x_b','local_pred_e_a','local_pred_e_b','control_pred_e_a','control_pred_e_b']}
                if z['observed_e_a']*z['observed_e_b']>=0:continue
                orient=[np.sign(z['observed_e_'+s]) for s in 'ab']
                for label,prefix in [('encode','observed_e'),('external','observed_x'),('local','local_pred_e'),('distant','control_pred_e')]:
                    z[label]=min(sign*z[prefix+'_'+s] for s,sign in zip('ab',orient))
                if z['encode']<5:continue
                rows.append(dict(gene=gene,event=event,fid=fid,tissue_a=a,tissue_b=b,first=first,last=last,flags=q[['flagged_e_a','flagged_x_a','flagged_e_b','flagged_x_b']].any().any(),**z))
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'trajectory_opposed_paths.tsv',sep='\t',index=False)
    case=['event','first','last','tissue_a','tissue_b']
    for label,v in [('daily',out[out['last']==out['first']+1]),('longer embryonic',out[(out['last']>out['first']+1)&(out['last']<7)]),('longer through P0',out[(out['last']>out['first']+1)&(out['last']==7)])]:
        for cut in [5,10]:
            z=v[v.encode>=cut];yes=z[z.external>=cut];n=lambda t:len(t.drop_duplicates(case))
            print(label,cut,n(z),n(yes),yes.gene.unique(),n(yes[yes.local>=cut]),n(yes[yes.distant>=cut]))
    print(out.query('encode>=5 and external>=5 and local>=5').sort_values('external',ascending=False)[['gene','fid','tissue_a','tissue_b','first','last','encode','external','local','distant']].head(20).round(1).to_string(index=False))
if __name__=='__main__':main()
