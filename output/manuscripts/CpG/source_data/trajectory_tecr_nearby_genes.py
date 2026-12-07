"""Report local annotated genes and strand-aware outer gene starts for the nominated dyad."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
archive=root/'gene_coordinates.tsv.gz' if (root/'gene_coordinates.tsv.gz').exists() else root.parent/'all_switches_dec01/gene_coordinates.tsv.gz'
g=pd.read_table(archive).query("chrom=='chr8'").copy()
g['outer_tss0']=g.gene_start0.where(g.strand=='+',g.gene_end0-1)
g['distance_bp']=(g.outer_tss0-83622279).abs()
g[g.distance_bp<=50000].sort_values('distance_bp').to_csv(root/'trajectory_tecr_nearby_genes.tsv',sep='\t',index=False)
