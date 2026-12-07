"""Read the E15.5 24-hour Neurog2 intervention tracks at the two CpGs and cortical ATAC peak."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pybigtools
import pandas as pd
root=Path(__file__).resolve().parent
def extract(job):
    gsm,group,rep,context=job
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5583nnn/{gsm}/suppl/{gsm}_{group}_NOME_IUE24h_rep{rep}_{context}_cov5x.bw"
    rows=[]
    with pybigtools.open(url) as bw:
        for start,end,value in bw.records("chr15",79341000,79356000):
            rows.append(dict(gsm=gsm,group=group,rep=rep,context=context,start=start,end=end,value=value,url=url))
    return rows
if __name__=="__main__":
    jobs=[(gsm,group,rep,ctx) for gsm,group,rep in [("GSM5583708","GFP",1),("GSM5583709","GFP",2),("GSM5583715","NGN2",1),("GSM5583716","NGN2",2)] for ctx in ("CpG","GpC")]
    with ThreadPoolExecutor(4) as pool:
        d=pd.DataFrame([r for result in pool.map(extract,jobs) for r in result])
    d.to_csv(root/"trajectory_tmem184b_neurog2_nome.tsv.gz",sep="\t",index=False)
    print(d[(d.context=="CpG")&d.start.isin([79342242,79342243,79354783,79354784])][["gsm","start","value"]].to_string(index=False))
