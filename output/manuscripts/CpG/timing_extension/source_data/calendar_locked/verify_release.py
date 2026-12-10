"""Rebuild published tables in a temporary copy of the compact package."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import pandas as pd

SOURCE = Path(__file__).resolve().parent
CHECKS = [
    (["nominate.py"], ["early_rna_nominees.tsv", "rna_denominator.tsv"]),
    (["forecast.py"], ["calendar_contrasts.tsv.gz", "calendar_predictions.tsv.gz",
                       "calendar_folds.tsv", "calendar_weights.tsv", "calendar_gene_errors.tsv",
                       "calendar_scores.tsv", "calendar_comparisons.tsv"]),
    (["calendar_refits.py"], ["calendar_refits.tsv", "calendar_attribution.tsv"]),
    (["atlas_pairing.py"], ["atlas_pairing_scores.tsv", "atlas_pairing_refits.tsv"]),
    (["atlas_route_support.py"], ["atlas_route_support.tsv"]),
    (["independent_tissue_audit.py"], ["atlas_tissue_overlap_audit.tsv"]),
    (["fixed_rna.py"], ["fixed_rna_additions.tsv", "fixed_rna_scoring.tsv",
                        "fixed_rna_folds.tsv", "selected_distances.tsv"]),
    (["proximal.py", "--score-only"], ["proximal/"+name for name in
      ("calendar_scores.tsv", "calendar_predictions.tsv.gz", "calendar_refits.tsv", "calendar_attribution.tsv")]),
    (["fixed_rna.py", "--source", "proximal"], ["proximal/"+name for name in
      ("fixed_rna_additions.tsv", "fixed_rna_scoring.tsv", "fixed_rna_folds.tsv", "selected_distances.tsv")]),
    (["lens_score.py"], ["lens_denominators.tsv", "lens_gene_predictions.tsv", "lens_comparisons.tsv"]),
    (["lens_stability.py"], ["lens_direction.tsv", "lens_leave_one_specimen.tsv", "lens_common_sites.tsv"]),
]


def main():
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="cpg-table-verification-") as raw:
        tree=Path(raw)/"study"
        shutil.copytree(SOURCE,tree,ignore=shutil.ignore_patterns("raw","lens_raw","__pycache__"))
        for args, outputs in CHECKS:
            for name in outputs:
                (tree/name).unlink()
            process=subprocess.run([sys.executable,"-B",*args],cwd=tree,env=env,
                                   stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if process.returncode:
                raise RuntimeError(" ".join(args)+"\n"+process.stdout.decode("utf8","replace"))
            for name in outputs:
                pd.testing.assert_frame_equal(pd.read_table(tree/name),pd.read_table(SOURCE/name),
                                              atol=1e-10,rtol=1e-10)
            print("Reproduced",*args,f"({len(outputs)} tables)",flush=True)


if __name__=="__main__":
    main()
