"""Freeze thresholds separating every ENCODE specimen, then test all external specimens."""
from pathlib import Path
import numpy as np
import pandas as pd
def run(root):
    data=pd.read_table(root/'trajectory_exchange_junction_specimens.tsv.gz')
    for b in ['left','right']:
        den=data[b+'_inc']+data.skipping
        data[b]=(100*data[b+'_inc']/den).where(den>=20)
    data=data.dropna(subset=['left','right']).copy()
    data['mean']=(data.left+data.right)/2
    data['day']=data.stage.str.extract(r'^E(\d+)\.5$')[0].astype(int)-10
    rows=[]
    for start,suffix in [(0,''),(1,'_from_E11.5')]:
        matches=pd.read_table(root/('trajectory_exchange_junction_transfer'+suffix+'.tsv'))
        for p in matches[(matches.minrep==2)&matches.encode_covered&matches.external_covered].itertuples():
            bounds={}
            for series in ['ENCODE','GSE100685']:
                lows=[]; highs=[]
                for tissue,day in [(p.t1,p.day1),(p.t2,p.day2)]:
                    g=data[(data.series==series)&(data.event==p.event)&(data.tissue==tissue)&data.day.between(start,day)]
                    assert g.groupby('day').size().reindex(range(start,day+1)).ge(2).all()
                    x=g[p.measure]*p.direction
                    lows.append(x[g.day<day].max());highs.append(x[g.day==day].min())
                bounds[series]=(max(lows),min(highs))
            lo,hi=bounds['ENCODE'];xlo,xhi=bounds['GSE100685']
            threshold=(lo+hi)/2 if lo<hi else np.nan
            rows.append(dict(start=start,event=p.event,gene=p.gene,t1=p.t1,t2=p.t2,day1=p.day1,day2=p.day2,direction=p.direction,measure=p.measure,train_lo=lo,train_hi=hi,test_lo=xlo,test_hi=xhi,frozen=threshold,transfers=(xlo<=threshold<xhi) if lo<hi else None,margin=min(threshold-xlo,xhi-threshold) if lo<hi else np.nan))
    out=pd.DataFrame(rows)
    out.to_csv(root/'trajectory_exchange_junction_specimen_bounds.tsv',sep='\t',index=False)
    for (st,m),g in out.groupby(['start','measure']):
        print(st,m,len(g),g.frozen.notna().sum(),g.loc[g.transfers==True,['gene','t1','t2','frozen','margin']].round(2).to_dict('records'))
if __name__=='__main__':run(Path(__file__).resolve().parent)
