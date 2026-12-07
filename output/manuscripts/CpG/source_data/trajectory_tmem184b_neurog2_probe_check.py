import gzip,sys
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
def check(transcriptome):
    d=pd.read_table(root/"trajectory_tmem184b_neurog2_probes.tsv")
    words={}
    for row in d.itertuples():
        for k in (10,12,16):
            s=row.sequence[16-k:16+k].encode()
            words[row.junction,k]=(s,s.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1])
    matches=[]
    def record(header,parts):
        tags=header.decode().split("|")
        transcript=b"".join(parts)
        for (junction,k),pair in words.items():
            if any(w in transcript for w in pair):
                matches.append(dict(junction=junction,anchor=k,transcript=tags[0],gene=tags[5]))
    with gzip.open(transcriptome,"rb") as f:
        header=None;parts=[]
        for line in f:
            if line.startswith(b">"):
                if header:record(header,parts)
                header=line[1:].strip();parts=[]
            else:parts.append(line.strip().upper())
        if header:record(header,parts)
    m=pd.DataFrame(matches)
    m.to_csv(root/"trajectory_tmem184b_neurog2_probe_matches.tsv",sep="\t",index=False)
    print(m.groupby(["anchor","junction"]).gene.unique())
if __name__=="__main__":check(sys.argv[1])
