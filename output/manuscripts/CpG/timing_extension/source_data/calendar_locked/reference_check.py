"""Verify that each selected positive-strand genomic coordinate begins a GRCm38 CpG."""
from nominate import OUT,ROOT,put
import pandas as pd

def main():
    fasta=ROOT/"analysis/tissue_switches/heart_reference/genome.fa"
    idx=pd.read_table(str(fasta)+".fai",header=None,names=["chrom","size","offset","bases","bytes"]).set_index("chrom")
    assert idx.at["chr1","size"]==195471971
    records=[]
    with fasta.open("rb") as stream:
        for panel,folder in [("neighborhood",OUT),("proximal",OUT/"proximal")]:
            nominees=pd.read_table(folder/"early_disjoint_pairs.tsv").sort_values(["chrom","pos0"])
            for r in nominees.itertuples():
                t=idx.loc[r.chrom]
                seq=""
                for pos in [int(r.pos0),int(r.pos0)+1]:
                    stream.seek(int(t.offset+(pos//t.bases)*t.bytes+pos%t.bases))
                    seq+=stream.read(1).decode().upper()
                assert seq=="CG",(r.gene_id,r.chrom,r.pos0,seq)
                records.append((panel,r.gene_id,r.chrom,int(r.pos0),seq))
    put(pd.DataFrame(records,columns="panel gene_id chrom pos0 sequence".split()),"mm10_dyad_check.tsv")
    print("Validated genomic CpG coordinates",len(records),flush=True)
if __name__=="__main__":
    main()
