"""Does the methylation trajectory identify which tissue underwent each RNA trajectory?"""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
def shape(a,b):
    # Subtracting the tissue-pair mean at each day cancels a shared developmental clock.
    # Pearson correlation of the tissue differences then removes a constant between-tissue offset.
    a,b=a-a.mean(),b-b.mean()
    den=np.linalg.norm(a)*np.linalg.norm(b)
    return (a@b)/den if den>1e-8 else 0.
def run():
    a=P.parent/'all_switches_dec01'
    intervals=pd.read_table(a/'daily_all_junction_intervals.tsv.gz')
    selected=pd.read_table(a/'daily_one_discovery_per_event.tsv')
    features=pd.read_table(a/'cpg_discovery_depth_matched_pairs.tsv')
    counts=intervals.groupby('first').agg(eligible=('switch','size'),switching=('switch','sum'))
    counts['selected_events']=selected.groupby('first').event.nunique()
    counts['paired_events']=features.groupby('first').event.nunique()
    counts['paired_features']=features.groupby('first').fid.nunique()
    counts.to_csv(P/'trajectory_tissue_identity_discovery.tsv',sep='\t')
    discovery_step=(features.set_index('fid')['first']-10.5).astype(int).to_dict()
    rows=[]
    for source,prefix in [('ENCODE',''),('external','external_')]:
        d=pd.read_table(P/(prefix+'trajectory_predictions.tsv.gz')).query('step<6')
        for fid,v in d.groupby('fid'):
            groups={t:g.set_index('step') for t,g in v.groupby('tissue')}
            for t,u in combinations(groups,2):
                g=groups[t].join(groups[u],lsuffix='_1',rsuffix='_2',how='inner').sort_index()
                if len(g)<4:continue
                for subset in ('daily','outside_focal','outside_discovery','unflagged'):
                    h=g if subset=='daily' else g[g.index!=2] if subset=='outside_focal' else g[g.index!=discovery_step[fid]] if subset=='outside_discovery' else g[~(g.flagged_1|g.flagged_2)]
                    if len(h)<4:continue
                    y=(h.observed_1-h.observed_2).to_numpy()
                    values={m:shape(y,(h[m+'_pred_1']-h[m+'_pred_2']).to_numpy()) for m in ['local','control']}
                    rows.append(dict(source=source,subset=subset,gene=v.gene.iat[0],fid=fid,event=v.event.iat[0],tissue1=t,tissue2=u,intervals=','.join(map(str,h.index)),**values))
    d=pd.DataFrame(rows);d.to_csv(P/'trajectory_tissue_identity_pairs.tsv.gz',sep='\t',index=False)
    g=d.groupby(['source','subset','gene','event','tissue1','tissue2'])[['local','control']].mean().groupby(['source','subset','gene','event']).mean().groupby(['source','subset','gene']).mean().reset_index()
    g.to_csv(P/'trajectory_tissue_identity_genes.tsv',sep='\t',index=False)
    rows=[]
    for (source,subset),v in g.groupby(['source','subset']):
        dif=(v.local-v.control).to_numpy();rng=np.random.default_rng(21675)
        lo,hi=np.quantile(rng.choice(dif,(5000,len(dif))).mean(axis=1),[.025,.975])
        rows.append(dict(source=source,subset=subset,genes=len(v),pairs=len(d[(d.source==source)&(d.subset==subset)]),local=v.local.mean(),control=v.control.mean(),gain=dif.mean(),lo=lo,hi=hi))
    out=pd.DataFrame(rows);out.to_csv(P/'trajectory_tissue_identity_summary.tsv',sep='\t',index=False);print(out.to_string(index=False))
if __name__=='__main__':run()
