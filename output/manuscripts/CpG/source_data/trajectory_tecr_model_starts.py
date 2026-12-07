"""Audit the starts, splice chains and translated sequence of the two exchanging Tecr models."""
from pathlib import Path
from itertools import product
import gzip,re,sys
import pandas as pd
root=Path(__file__).resolve().parent
genes=['Tecr','Dnajb1']
leaders=['ENSMUST00000019382.16','ENSMUST00000165740.8']
def extract():
    sys.path.insert(0,str(root.parent))
    from p39_responder_branches import reference_sequence
    gtf=root.parent/'heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz'
    out=[]
    with gzip.open(gtf,'rt') as f:
        for line in f:
            if not any(f'gene_name "{g}"' in line for g in genes):continue
            c,_,feat,a,b,_,strand,phase,tags=line.rstrip().split('\t')
            if feat not in ['exon','CDS']:continue
            get=lambda k:re.search(fr'{k} "([^"]+)"',tags)[1]
            tx=get('transcript_id');a=int(a)-1;b=int(b)
            seq=''
            if feat=='CDS' and tx in leaders:
                seq=reference_sequence(c,a,b)
                if strand=='-':seq=seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
            out.append(dict(gene=get('gene_name'),tx=tx,biotype=get('transcript_type'),strand=strand,feat=feat,start0=a,end0=b,phase=phase,seq=seq))
    pd.DataFrame(out).to_csv(root/'trajectory_tecr_reference_features.tsv',sep='\t',index=False)
def run():
    f=root/'trajectory_tecr_reference_features.tsv'
    if not f.exists():extract()
    v=pd.read_table(f)
    code=dict(zip(map(''.join,product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
    rows=[]
    for tx,g in v.groupby('tx'):
        ex=g[g.feat=='exon'].sort_values('start0',ascending=g.strand.iloc[0]=='+')
        start=ex.iloc[0];cds=g[g.feat=='CDS'].sort_values('start0',ascending=g.strand.iloc[0]=='+')
        protein=''
        if tx in leaders:
            nuc=''.join(cds.seq)
            assert len(nuc)%3==0 and nuc.startswith('ATG')
            protein=''.join(code[nuc[i:i+3]] for i in range(0,len(nuc),3));assert '*' not in protein
        rows.append(dict(tx=tx,gene=start.gene,biotype=start.biotype,first_exon_start0=start.start0,first_exon_end0=start.end0,
                         tss0=start.start0 if start.strand=='+' else start.end0-1,exons=len(ex),translation=protein))
    out=pd.DataFrame(rows);out.to_csv(root/'trajectory_tecr_model_starts.tsv',sep='\t',index=False)
    include,skip=[out.set_index('tx').at[t,'translation'] for t in leaders]
    places=[i for i in range(len(skip)+1) if include[:i]+include[i+15:]==skip]
    print('protein lengths',len(include),len(skip),'exact removal(s)',[(i+1,include[i:i+15]) for i in places])
    print(out[out.tx.isin(leaders)].drop(columns='translation').to_string(index=False))
if __name__=='__main__':run()
