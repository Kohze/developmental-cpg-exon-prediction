"""Summarize chr15 comparisons with the Tmem184b region, retaining the actual search scope."""
from pathlib import Path
import pandas as pd
def run(root):
    windows=pd.read_table(root/'trajectory_tmem184b_chromosome_windows.tsv.gz')
    same=windows[windows.early_day.eq(13)&windows.direction.eq(1)]
    target=same[same.start.eq(79338657)].iloc[0]
    assert target.pos0==79354783 and target.complete==737 and target.forebrain_peak
    other=windows[(windows.start-target.start).abs()>1000000].copy()
    fixed=other[other.early_day.eq(13)&other.direction.eq(1)].copy()
    rows=[]
    for label,table in [('fixed dates and gain',fixed),('comparable site count',fixed[fixed.complete.between(.9*target.complete,1.1*target.complete)]),('strong early gain',fixed[fixed.min_early>=target.min_early]),('all five day pairs and both signs',other)]:
        table=table.copy()
        table['timed']=table.forebrain_peak.eq(True)
        table['as_large']=table.timed & table.weakest.ge(target.weakest-1e-8)
        per=table.groupby('start')[['timed','as_large']].any()
        rows.append(dict(comparison=label,windows=len(per),forebrain_peak=sum(per.timed),at_least_target=sum(per.as_large),selections=len(table),threshold=target.weakest))
    out=pd.DataFrame(rows)
    out.to_csv(root/'trajectory_tmem184b_chromosome_summary.tsv',sep='\t',index=False)
    print(out.to_string(index=False))
if __name__=='__main__':run(Path(__file__).resolve().parent)
