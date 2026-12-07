"""Compare complete M21 coding models for the two Tmem184b cassette routes."""
from pathlib import Path
from itertools import product
CODE=dict(zip(map("".join,product("TCAG",repeat=3)),"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
import pandas as pd
import sys
def run(root):
    path=root/'trajectory_tmem184b_coding_segments.tsv'
    if not path.exists():
        sys.path.insert(0,str(root.parent))
        from p39_responder_branches import reference_sequence
        g=pd.read_table(root/'trajectory_tmem184b_gene_features.tsv').query("gene=='Tmem184b' and feature=='CDS'").copy()
        g['coding']=g.apply(lambda x:reference_sequence('chr15',x.start,x.end).translate(str.maketrans('ACGT','TGCA'))[::-1],axis=1)
        g.to_csv(path,sep='\t',index=False)
    data=pd.read_table(path)
    records=[]
    for tx,g in data.groupby('tx'):
        g=g.sort_values('end',ascending=False)
        seq=''.join(g.coding)
        protein=''.join(CODE[seq[i:i+3]] for i in range(0,len(seq)-2,3))
        complete=seq.startswith('ATG') and len(seq)%3==0 and '*' not in protein
        cassette=g.start.eq(79363657)&g.end.eq(79363678)
        records.append(dict(transcript=tx,cassette=cassette.any(),first_coding_base=g.end.iloc[0]-1,last_coding_base=g.start.iloc[-1],complete=complete,length=len(protein),protein=protein))
    out=pd.DataFrame(records)
    out.to_csv(root/'trajectory_tmem184b_coding_models.tsv',sep='\t',index=False)
    print(out.drop(columns='protein').to_string(index=False))
    for inc in out[out.cassette].itertuples():
        for skip in out[~out.cassette].itertuples():
            positions=[i for i in range(skip.length+1) if inc.protein[:i]+inc.protein[i+7:]==skip.protein]
            if positions:print(inc.transcript,skip.transcript,[(i+1,inc.protein[i:i+7]) for i in positions])
if __name__=='__main__':run(Path(__file__).resolve().parent)
