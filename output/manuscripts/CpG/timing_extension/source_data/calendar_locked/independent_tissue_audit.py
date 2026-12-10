"""Reconstruct the CD-1 grid fit from weighted absolute-deviation breakpoints."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd


ROOT=Path(__file__).resolve().parent
GRID=np.arange(-20,21)/20


def costs(x,y):
    """Cost relative to the zero slope. Zero predictors have constant absolute loss."""
    x,y=x.ravel(),y.ravel()
    observed=x!=0
    ratio=y[observed]/x[observed]
    weights=np.abs(x[observed])
    order=np.argsort(ratio)
    weights,ratio=weights[order],ratio[order]
    cw=np.r_[0,np.cumsum(weights)]
    cm=np.r_[0,np.cumsum(weights*ratio)]
    ix=np.searchsorted(ratio,GRID,side="right")
    values=GRID*(2*cw[ix]-cw[-1])+cm[-1]-2*cm[ix]
    return (values-values[len(GRID)//2])/len(x)


def main(folder):
    training=pd.read_table(folder/"atlas_pairing_training.tsv.gz")
    scoring=pd.read_table(folder/"atlas_pairing_scoring.tsv.gz")
    assert not training.event.duplicated().any() and not scoring.duplicated(["event","start"]).any()
    sets=[[],[],[],[]]
    for b0,l0,b1,l1 in product(range(4),repeat=4):
        index=(2 if b0!=b1 else 0)+(1 if l0!=l1 else 0)
        sets[index].append((b0,l0,b1,l1))
    assert [len(x) for x in sets]==[16,48,48,144]
    names=["both reused","brain reused","liver reused","both distinct","independent","average"]
    genes=sorted(set(training.gene_id)|set(scoring.gene_id))
    positions={g:i for i,g in enumerate(genes)}
    by_gene=np.zeros((len(names),len(genes),len(GRID)))
    for g,t in training.groupby("gene_id"):
        i=positions[g]
        m=t[["brain_m"+str(j) for j in range(4)]].to_numpy()
        n=t[["liver_m"+str(j) for j in range(4)]].to_numpy()
        a,b=t.early.to_numpy()[:,None],t.late.to_numpy()[:,None]
        for s,schedules in enumerate(sets):
            b0,l0,b1,l1=np.array(schedules).T
            x=n[:,l0]-m[:,b0]-a
            y=b-(n[:,l1]-m[:,b1])
            by_gene[s,i]=costs(x,y)
        by_gene[4,i]=np.average(by_gene[:4,i],axis=0,weights=[len(x) for x in sets])
        med=(n.mean(axis=1)-m.mean(axis=1))[:,None]
        by_gene[5,i]=costs(med-a,b-med)
    summary=[]
    all_genes=[]
    for mode,c in zip(names,by_gene):
        left_out=c.sum(axis=0)-c
        tie_order=np.lexsort((GRID,np.abs(GRID)))
        minima=left_out.min(axis=1)
        ix=(left_out[:,tie_order]<=minima[:,None]+1.e-9).argmax(axis=1)
        coef=pd.Series(GRID[tie_order[ix]],index=genes)
        frame=scoring.assign(coefficient=scoring.gene_id.map(coef))
        frame["mae"]=(frame.target-frame.prior*frame.coefficient).abs()
        frame["equal"]=frame.target.abs()
        grouped=frame.groupby(["gene_id","event"])[["mae","equal"]].mean().groupby("gene_id").mean()
        grouped["coef"]=coef
        grouped["design"]=mode
        all_genes.append(grouped.reset_index())
        summary.append(dict(design=mode,genes=len(grouped),events=frame.event.nunique(),contrasts=len(frame),
                           coefficient=grouped.coef.median(),mae=grouped.mae.mean(),equal_mae=grouped.equal.mean()))
    audit=pd.concat(all_genes,ignore_index=True)
    ref=pd.read_table(folder/"atlas_pairing_gene_errors.tsv")
    modes={"both reused":"reuse","both distinct":"distinct","independent":"independent","average":"mean"}
    for name,other in modes.items():
        pair=audit.query("design==@name").merge(ref.query("design==@other"),on="gene_id",validate="one_to_one")
        assert len(pair)==scoring.gene_id.nunique()
        assert np.allclose(pair.coef,pair.coefficient,atol=1.e-9)
        assert np.max(np.abs(pair.mae-pair.error))<1.e-7
    pd.DataFrame(summary).to_csv(folder/"atlas_tissue_overlap_audit.tsv",sep="\t",index=False,float_format="%.8g")
    print(pd.DataFrame(summary).to_string(index=False),flush=True)


if __name__=="__main__":
    main(ROOT)
