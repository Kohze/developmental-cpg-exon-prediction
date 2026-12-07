"""Read the deposited unstranded STAR gene counts from the four 24-hour intervention libraries."""
import io
from pathlib import Path
import pandas as pd
import requests
root=Path(__file__).resolve().parent
def run():
    # Keep versioned source IDs in the output, matching the M21 gene names.
    ids=pd.read_table(root/"trajectory_tmem184b_neurog2_gene_ids.tsv").set_index("ensembl").gene
    rows=[]
    for gsm,group,rep in [("GSM5583710","GFP",1),("GSM5583711","GFP",2),("GSM5583717","NGN2",1),("GSM5583718","NGN2",2)]:
        url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5583nnn/{gsm}/suppl/{gsm}_{group}_RNA_IUE24h_rep{rep}_ReadsPerGene.txt.gz"
        response=requests.get(url,timeout=60)
        response.raise_for_status()
        d=pd.read_table(io.BytesIO(response.content),compression="gzip",header=None,names=["id","unstranded","forward","reverse"])
        d=d[d.id.str.startswith("ENSMUSG")].copy()
        total=d.unstranded.sum()
        d["gene"]=d.id.str.split(".").str[0].map(ids)
        for r in d.dropna().itertuples():
            rows.append(dict(gsm=gsm,group=group,rep=rep,gene=r.gene,transcriptome_gene_id=r.id,
                             assigned=total,count=r.unstranded,cpm=1e6*r.unstranded/total,url=url))
    out=pd.DataFrame(rows)
    assert len(out)==20
    out.to_csv(root/"trajectory_tmem184b_neurog2_gene_counts.tsv",sep="\t",index=False)
if __name__=="__main__":run()
