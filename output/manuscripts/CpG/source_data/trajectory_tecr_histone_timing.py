"""Compare histone changes at the RNA-defined switch dates with the full prenatal series."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def run():
    data=pd.read_table(root/'trajectory_tecr_histone_profile.tsv.gz')
    assert data.file.nunique()==252
    features=data[data.feature!='profile'].copy()
    profile=data[data.feature=='profile'].copy()
    region=profile.groupby('file').signal.median()
    # Subtract a common regional level from every focal window in each track.
    features['relative']=features.signal-features.file.map(region)
    rows=[]
    for (feature,tissue,mark),g in features.groupby(['feature','tissue','mark']):
        end={'hindbrain':12.5,'midbrain':13.5,'forebrain':14.5}[tissue]
        for metric in ['signal','relative']:
            m=g.groupby('age')[metric].mean()
            delta=m.diff()
            a=g.loc[g.age==end-1,metric];b=g.loc[g.age==end,metric]
            assert len(a)==len(b)==2 and len(m)==7
            rows.append(dict(feature=feature,tissue=tissue,mark=mark,metric=metric,early=m[end-1],late=m[end],change=delta[end],
                             min_change=b.min()-a.max(),max_change=b.max()-a.min(),rank_gain=delta.rank(ascending=False,method='min')[end],
                             rank_loss=delta.rank(method='min')[end],switch=end))
    out=pd.DataFrame(rows)
    out.to_csv(root/'trajectory_tecr_histone_timing.tsv',sep='\t',index=False)
    print(out.query("feature=='CpG' and metric=='signal'").pivot(index='mark',columns='tissue',values='change').round(3))
    print(out[(out.mark=='H3K4me3')&(out.feature=='CpG')].round(2).to_string(index=False))
    print(out.groupby(['feature','mark','metric']).agg(gain=('rank_gain','max'),loss=('rank_loss','max')).query('gain==1 or loss==1'))
if __name__=='__main__':run()
