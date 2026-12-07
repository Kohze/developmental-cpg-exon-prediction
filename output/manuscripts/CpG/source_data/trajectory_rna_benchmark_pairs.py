"""Compare within-tissue and tissue-difference agreement on identical tissue pairs and days."""
from trajectory_rna_benchmark import R,corr,peak,summarize,preds
from itertools import combinations
import numpy as np
import pandas as pd
def run():
    d=pd.read_table(R/'trajectory_rna_benchmark_intervals.tsv.gz')
    features=pd.read_table(R.parent/'all_switches_dec01/cpg_discovery_depth_matched_pairs.tsv').set_index('fid')
    rows=[]
    for fid,v in d.groupby('fid'):
        by={t:h.set_index('step').sort_index() for t,h in v.groupby('tissue')}
        for l,r in combinations(sorted(by),2):
            dates=by[l].index.intersection(by[r].index)
            for subset in ['all','omit_discovery','unflagged']:
                times=dates
                if subset=='omit_discovery':times=times[times!=int(features.at[fid,'first']-10.5)]
                if subset=='unflagged':
                    bad=by[l].loc[times,['flagged_e','flagged_x']].any(axis=1)|by[r].loc[times,['flagged_e','flagged_x']].any(axis=1)
                    times=times[~bad]
                if len(times)<4:continue
                a,b=by[l].loc[times],by[r].loc[times]
                row=dict(gene=v.gene.iat[0],event=v.event.iat[0],fid=fid,tissues=l+' / '+r,subset=subset,days=','.join(map(str,times)))
                for p in preds:
                    for m,func in [('shape',corr),('peak',peak)]:
                        xs,ys=[g[p].to_numpy() for g in (a,b)],[g.target.to_numpy() for g in (a,b)]
                        for name,val in [('within',np.mean([func(x,y) for x,y in zip(xs,ys)])),('between',func(xs[0]-xs[1],ys[0]-ys[1]))]:
                            row[name+'_'+m+'_'+p]=val
                        row['difference_'+m+'_'+p]=row['within_'+m+'_'+p]-row['between_'+m+'_'+p]
                rows.append(row)
    z=pd.DataFrame(rows);z.to_csv(R/'trajectory_rna_benchmark_paired.tsv.gz',sep='\t',index=False)
    summ=[]
    for subset,v in z.groupby('subset'):
        for name in ['within','between','difference']:
            cols={s:s.removeprefix(name+'_') for s in v if s.startswith(name+'_')}
            summ.extend(summarize(v.rename(columns=cols),['tissues'],['shape','peak'],subset+'_'+name))
    out=pd.DataFrame(summ);out.to_csv(R/'trajectory_rna_benchmark_paired_summary.tsv',sep='\t',index=False)
    print(out.query("metric=='shape' and source=='local_minus_distant'").round(3).to_string(index=False))
if __name__=='__main__':run()
