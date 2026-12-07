"""Report every expected assay/library combination, including unobserved CpGs."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
d=pd.read_table(root/"trajectory_tmem184b_neurog2_nome.tsv.gz")
rows=[]
for (gsm,group,rep),g in d.groupby(["gsm","group","rep"]):
    for name,p in [("loss",79342242),("gain",79354783)]:
        region=g[g.context.eq("CpG")&g.start.lt(p+2)&g.end.gt(p)]
        row=dict(gsm=gsm,group=group,rep=rep,site=name,pos0=p,calls=len(region))
        if len(region):
            assert len(region)==1
            r=region.iloc[0];row.update(signal=r.value,track_start=r.start,track_end=r.end)
        rows.append(row)
pd.DataFrame(rows).to_csv(root/"trajectory_tmem184b_neurog2_nome_sites.tsv",sep="\t",index=False)
