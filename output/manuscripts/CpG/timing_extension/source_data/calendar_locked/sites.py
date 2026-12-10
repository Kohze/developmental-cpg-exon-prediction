"""Use four early WGBS specimens to choose sites and match disjoint controls."""
import networkx as nx
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from nominate import OUT,SOURCE,TISSUES,put

def dna_manifest():
    df=pd.read_table(SOURCE/"wgbs_manifest.tsv")
    df=df.loc[df.tissue.isin(TISSUES) & df.stage.str.startswith("embryonic")].copy()
    df["age"]=df.stage.str.split().str[1].astype(float)
    df=df.loc[df.age.between(11.5,16.5)].sort_values(["tissue","age","biosample"])
    assert df.groupby(["tissue","age"]).size().eq(2).all() and df.biosample.is_unique
    fields=["file_accession","md5","biosample","tissue","age","biological_replicate","relative_path","download_url",
            "experiment_flags","portal_export_not_compliant","portal_export_error"]
    return df[fields]

def parquet(spec):
    return pq.ParquetFile(SOURCE/"wgbs_dyads"/(spec.file_accession+"_"+spec.md5+".parquet"))

def region_groups(q,chrom,lo,hi):
    # Closed coordinate ranges; row-group extrema can overlap across chromosomes.
    ids=[]
    for i in range(q.num_row_groups):
        rg=q.metadata.row_group(i)
        c,p=[rg.column(k).statistics for k in (0,1)]
        if c.min<=chrom<=c.max and ((lo<=p.max)&(hi>=p.min)).any():
            ids.append(i)
    return ids

def lock_sites(genes,manifest,flank=50000):
    outputs=[]
    for tissue, panel in genes.groupby("discovery"):
        samples=list(manifest.loc[(manifest.tissue==tissue)&manifest.age.isin([11.5,12.5])].itertuples())
        assert [x.age for x in samples]==[11.5,11.5,12.5,12.5]
        pars=[parquet(s) for s in samples]
        for chrom,block in panel.groupby("chrom"):
            lo=(block.gene_start0-flank).to_numpy()
            hi=(block.gene_end0+flank-2).to_numpy()
            # Sorted interval starts and cumulative end implement membership in the union.
            order=np.argsort(lo)
            starts,ends=lo[order],np.maximum.accumulate(hi[order])
            entries=[]
            for i,q in enumerate(pars):
                group=region_groups(q,chrom,starts,ends)
                frame=q.read_row_groups(group).to_pandas()
                frame=frame.loc[(frame.chrom==chrom)&(frame.depth>=5)]
                pos=frame.pos0.to_numpy()
                where=np.searchsorted(starts,pos,side="right")-1
                frame=frame.loc[(where>=0)&(pos<=ends[np.maximum(where,0)])].set_index("pos0")
                entries.append(pd.DataFrame({f"d{i}":frame.depth,f"p{i}":frame.depth_times_pct/frame.depth}))
            m=pd.concat(entries,axis=1,join="inner").sort_index()
            old,new=m[["p0","p1"]].to_numpy(),m[["p2","p3"]].to_numpy()
            delta=new.mean(axis=1)-old.mean(axis=1)
            m["delta"]=delta
            m["strength"]=np.abs(delta)
            m["gap"]=np.where(delta>=0,new.min(axis=1)-old.max(axis=1),old.min(axis=1)-new.max(axis=1))
            m["spread"]=(np.ptp(old,axis=1)+np.ptp(new,axis=1))/2
            m["baseline"]=old.mean(axis=1)
            m["coverage"]=m[["d0","d1","d2","d3"]].median(axis=1)
            for gene in block.itertuples():
                sub=m.loc[gene.gene_start0-flank:gene.gene_end0+flank-2]
                good=sub.loc[(sub.strength>=15)&(sub.gap>=5)].reset_index().sort_values(
                    ["strength","gap","pos0"],ascending=[False,False,True])
                if good.empty:
                    outputs.append(dict(gene_id=gene.gene_id,observable_sites=len(sub),qualified_sites=0))
                    continue
                row=good.iloc[0].to_dict()
                row.update(gene_id=gene.gene_id,observable_sites=len(sub),qualified_sites=len(good))
                outputs.append(row)
    return genes.merge(pd.DataFrame(outputs),on="gene_id",validate="one_to_one",suffixes=("_rna","_dna"))

def pair_sites(locked):
    rows=[]
    calipers=np.array([5,10,5,np.log2(1.5)])
    for tissue,grp in locked.dropna(subset=["pos0"]).sort_values("gene_id").groupby("discovery"):
        x=grp.reset_index(drop=True)
        var=np.column_stack([x.strength_dna,x.baseline,x.spread,np.log2(x.coverage)])
        graph=nx.Graph()
        for i in range(len(x)):
            dist=np.abs(var-var[i])/calipers
            keep=(np.arange(len(x))>i)&(x.chrom!=x.chrom[i])&(dist.max(axis=1)<=1)
            for j in np.flatnonzero(keep):
                cost=float((dist[j]**2).sum())
                graph.add_edge(i,j,weight=-cost)
        pairs=sorted(sorted(p) for p in nx.max_weight_matching(graph,maxcardinality=True))
        for i,j in pairs:
            for a,b in [(i,j),(j,i)]:
                row=x.iloc[a].to_dict()
                row.update(partner=x.gene_id[b],partner_gene=x.gene[b],pair_id=x.gene_id[i]+"|"+x.gene_id[j],
                           match_cost=-graph[i][j]["weight"])
                rows.append(row)
    return pd.DataFrame(rows)

def measure_sites(selected,manifest):
    records=[]
    for s in manifest.itertuples():
        q=parquet(s)
        row_groups=set()
        for chrom,grp in selected.groupby("chrom"):
            pos=np.sort(grp.pos0.to_numpy(int))
            row_groups.update(region_groups(q,chrom,pos,pos))
        # Restrict to nominated sites before assembling samples.
        vals=[]
        for i in sorted(row_groups):
            part=q.read_row_group(i).to_pandas()
            part=part.loc[part.pos0.isin(selected.pos0) & (part.depth>=5)]
            if len(part):vals.append(part)
        dna=pd.concat(vals,ignore_index=True) if vals else pd.DataFrame(columns=["chrom","pos0","depth","depth_times_pct"])
        frame=selected[["gene_id","chrom","pos0"]].merge(dna,on=["chrom","pos0"],how="left",validate="many_to_one")
        frame["pct"]=frame.depth_times_pct/frame.depth
        records.append(frame.assign(tissue=s.tissue,age=s.age,biosample=s.biosample,file=s.file_accession))
    return pd.concat(records,ignore_index=True)

def main():
    manifest=dna_manifest()
    put(manifest,"fetal_dna_specimens.tsv")
    genes=pd.read_table(OUT/"early_rna_nominees.tsv")
    locked=lock_sites(genes,manifest)
    put(locked,"early_cpg_nominees.tsv")
    selected=pair_sites(locked)
    put(selected,"early_disjoint_pairs.tsv")
    print("Passing RNA, qualifying CpG, matched CpG genes:",len(genes),locked.pos0.notna().sum(),len(selected),flush=True)
    data=measure_sites(selected,manifest)
    put(data,"selected_site_measurements.tsv.gz")
    for s in selected.itertuples():
        check=data[(data.gene_id==s.gene_id)&(data.tissue==s.discovery)].groupby("age").pct.mean()
        np.testing.assert_allclose(check[12.5]-check[11.5],s.delta)
    assert selected.gene_id.is_unique and selected.groupby("pair_id").size().eq(2).all()

if __name__=="__main__":
    main()
