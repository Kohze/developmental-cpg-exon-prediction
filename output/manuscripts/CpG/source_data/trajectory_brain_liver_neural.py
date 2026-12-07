"""Compare fetal exon changes to independently sorted cortical cells and Srrm4 loss."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument('--archive',type=Path)
archive = parser.parse_args().archive
keys=['gene','event']
candidates=pd.read_table(root/'trajectory_replicated_contrast_tissue_components.tsv')
eligible=pd.read_table(root/'trajectory_replicated_contrast_events.tsv')
eligible=eligible[eligible.pair.str.contains('liver')][keys].drop_duplicates()
source=root/'trajectory_brain_liver_sorted_counts.tsv.gz'
if archive:
    reads=pd.read_table(archive/'all_switches_dec01/daily_sorted_and_tet3_rna_specimens.tsv.gz')
    reads[reads.study.eq('SRP102347')].merge(eligible,on=keys).to_csv(source,sep='\t',index=False)
sorted_counts=pd.read_table(source)
sorted_counts['group']=sorted_counts.sample_title.str.startswith('neurons').map({True:'neuron',False:'progenitor'})
mutant=pd.read_table(root/'trajectory_elmo2_srrm4_panel_counts.tsv.gz').merge(eligible,on=keys)
def comparison(frame,group,first,second,expected):
    frame=frame.copy()
    for b in ['left','right']:
        den=frame[b+'_inc']+frame[b+'_skip']
        frame[b]=(100*frame[b+'_inc']/den).where(den>=20)
    g=frame.groupby(keys+[group])[['left','right']]
    enough=g.count().eq(expected).all(axis=1).unstack().reindex(columns=[first,second]).fillna(False).all(axis=1)
    mean=g.mean()
    delta=(mean.xs(first,level=group)-mean.xs(second,level=group)).loc[enough]
    out=delta.assign(mean=delta.mean(axis=1))
    for sign, label in [(1,'up'),(-1,'down')]:
        signed=frame.copy()
        signed[['left','right']]*=sign
        groups=signed.groupby(keys+[group])[['left','right']]
        gap=groups.min().xs(first,level=group)-groups.max().xs(second,level=group)
        out[label+'_gap']=gap.min(axis=1)
    return out
result=eligible.set_index(keys)
for label,frame,group,first,second in [('sorted',sorted_counts,'group','neuron','progenitor'),
                                       *[(t,v,'genotype','Control','KO') for t,v in mutant.groupby('tissue')]]:
    result=result.join(comparison(frame,group,first,second,2).add_prefix(label+'_'))
dev=candidates.groupby(keys).brain_enc
assert (dev.min()*dev.max()>0).all()
result=result.join(np.sign(dev.mean()).rename('development_direction'))
result.to_csv(root/'trajectory_brain_liver_neural_comparisons.tsv',sep='\t')
test=result.dropna(subset=['development_direction'])
print('candidate and background counts',len(test),len(result)-len(test))
for label in ['sorted','cortex','hippocampus']:
    val=test[[label+'_left',label+'_right']].mul(test.development_direction,axis=0).dropna()
    print(label,len(val),'aligned both', (val.min(axis=1)>0).sum(),'at least 10 both',(val.min(axis=1)>=10).sum(),
          'median oriented',val.mean(axis=1).median())
v=test.copy()
for label in ['sorted','cortex','hippocampus']:
    v[label]=v[[label+'_left',label+'_right']].mul(v.development_direction,axis=0).min(axis=1,skipna=False)
print(v[['sorted','cortex','hippocampus']].round(1).to_string())

for label in ['sorted','cortex','hippocampus']:
    gap=np.where(test.development_direction>0,test[label+'_up_gap'],test[label+'_down_gap'])
    print(label,'complete replicate separation',sum(gap>0))
background=result[result.development_direction.isna()].sorted_mean.dropna()
print('background',len(background),'absolute sorted median',background.abs().median())
