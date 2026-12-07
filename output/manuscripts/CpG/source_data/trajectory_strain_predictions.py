"""Repeat the frozen local/distant prediction comparison within recorded WGBS strains."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
STAGES=[f'E{day}.5' for day in range(10,17)]+['P0']
def run(root,archive):
    provenance=root/'trajectory_strain_endpoints.tsv'
    if archive:
        manifest=pd.read_table(archive/'wgbs_manifest.tsv')
        manifest['stage']=manifest.stage.str.replace(r'^embryonic ([\d.]+) days$',r'E\1',regex=True).replace('postnatal 0 days','P0')
        use=manifest[manifest.stage.isin(STAGES)]
        use[['stage','tissue','file_accession','biosample','donor_record','strain']].to_csv(provenance,sep='\t',index=False)
    m=pd.read_table(provenance)
    assert m.groupby('stage').strain.nunique().eq(1).all()
    strain=m.groupby('stage').strain.first()
    matches=np.array([strain[a]==strain[b] for a,b in zip(STAGES,STAGES[1:])])
    pairfile=root/'cpg_discovery_depth_matched_pairs.tsv'
    if not pairfile.exists():pairfile=root.parent/'all_switches_dec01'/pairfile.name
    pairs=pd.read_table(pairfile)[['fid','first','last']]
    rows=[]
    for series,file in [('ENCODE','trajectory_predictions.tsv.gz'),('GSE100685','external_trajectory_predictions.tsv.gz')]:
        d=pd.read_table(root/file).merge(pairs,on='fid',validate='many_to_one')
        first='E'+d['first'].astype(str);last='E'+d['last'].astype(str)
        assert first.isin(strain.index).all() and last.isin(strain.index).all()
        calibration_strain=first.map(strain)
        target_start=d.step.map(dict(enumerate(STAGES)))
        same=(matches[d.step] & calibration_strain.eq(last.map(strain)) &
              calibration_strain.eq(target_start.map(strain)))
        different_day=target_start.ne(first)
        for label,mask in [('all',np.ones(len(d),bool)),('same strain',same),('same strain, different interval',same&different_day)]:
            v=d[mask]
            cols=['local_error','control_error','zero_error']
            g=v.groupby(['gene','event','tissue','step'])[cols].mean().groupby(['gene','event','tissue']).mean().groupby(['gene','event']).mean().groupby('gene').mean()
            w=np.random.default_rng(62534).multinomial(len(g),np.full(len(g),1/len(g)),size=10000)/len(g)
            for ref in ['control_error','zero_error']:
                diff=g.local_error-g[ref];lo,hi=np.quantile(w@diff,[.025,.975])
                rows.append(dict(series=series,subset=label,baseline=ref,rows=len(v),genes=len(g),tissues=v.tissue.nunique(),
                                 local=g.local_error.mean(),comparator=g[ref].mean(),difference=diff.mean(),lower=lo,upper=hi))
    out=pd.DataFrame(rows)
    out.to_csv(root/'trajectory_strain_predictions.tsv',sep='\t',index=False)
    print(out.round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path)
    run(ROOT,p.parse_args().archive)
