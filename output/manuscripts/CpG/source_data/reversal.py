"""Evaluate RNA excursions and returns on three consecutive daily observations."""
from trajectory_test import HERE,contrast
import pandas as pd
import numpy as np
def main():
    for prefix in ['', 'external_']:
        f=pd.read_table(HERE/(prefix+'trajectory_predictions.tsv.gz')).query('step < 6')
        g=f.copy();g.step-=1
        z=f.merge(g,on=['fid','gene','event','tissue','step'],suffixes=('_out','_back'),validate='one_to_one')
        def returned(a,b):
            return (a*b<0)&((a+b).abs()<=.5*a.abs())
        z=z[returned(z.observed_out,z.observed_back)&(z.observed_out.abs()>=10)].copy()
        for model in ['local','control']:
            a=z[model+'_pred_out'];b=z[model+'_pred_back']
            z[model]=returned(a,b)&(a*z.observed_out>0)&(a.abs()>=5)
        z.to_csv(HERE/(prefix+'reversal_cases.tsv.gz'),sep='\t',index=False)
        out=[]
        for name,g in [('all',z),('both_boundaries_supported',z[z.strong_out&z.strong_back])]:
            if len(g)==0:continue
            av=g.groupby(['gene','event','tissue','step'])[['local','control']].mean().groupby(['gene','event','tissue']).mean().groupby(['gene','event']).mean().groupby('gene').mean()*100
            x,lo,hi=contrast(av.local-av.control)
            out.append(dict(subset=name,genes=len(av),observations=len(g),local_pct=av.local.mean(),distant_pct=av.control.mean(),diff=x,lo=lo,hi=hi))
        o=pd.DataFrame(out);o.to_csv(HERE/(prefix+'reversal_summary.tsv'),sep='\t',index=False);print(prefix,o)
if __name__=='__main__':main()

