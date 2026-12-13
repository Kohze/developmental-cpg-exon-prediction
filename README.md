# Do CpG measurements improve developmental exon-inclusion predictions beyond earlier RNA?

Robin Gounder and Samuel Schmidt

[Current paper](preprint/article.pdf) · [LaTeX source](preprint/article.tex) · [Reproduction guide](preprint/README.md) · [Versioned release](https://github.com/Kohze/developmental-cpg-exon-prediction/releases/tag/preprint-v1)

The current manuscript, its figures and the additional analyses are in [preprint](preprint/). The release includes the print PDF, a ZIP of that directory and SHA-256 checksums. The release tag identifies the repository revision with the supporting study files. Please cite this version when using these analyses.

## Previous edition and supporting resources

The output directory preserves the earlier editions and underlying data. The instructions below apply to those files. Current build instructions are in [preprint](preprint/README.md).

[Previous short edition](output/manuscripts/CpG_exon_prediction.pdf) · [Editable manuscript](output/manuscripts/CpG/timing_extension/manuscript.md) · [LaTeX source](output/manuscripts/CpG_exon_prediction.tex)

The test covers 654 developmental tissue contrasts in 97 genes. Reusing the middle specimen in adjacent training changes gave a negative median RNA weight. Using the other specimen gave a positive weight and reduced error in the opposite RNA series by 0.875 points with ENCODE training and 0.741 points in reverse. Adding local CpG to the separate-specimen predictor changed error by +0.054 and 0.000 points. Across disjoint training and scoring ages, the specimen-assignment effect persisted and equal tissue changes gave lower observed error than the separate-specimen RNA predictor.

**Keywords** DNA methylation, CpG, alternative splicing, exon inclusion, mouse development, RNA sequencing, prediction error, replicate sampling.

Focused Figure 1 benchmarks the RNA and CpG rules against equal tissue changes. Figures 2 and 3 show the specimen assignment and transfer to disjoint ages.

Figure 4 tests frozen predictions against 139 RNA comparisons in an independent CD-1 organ atlas. The 1.616-point advantage of separating middle specimens fell to 0.101 points in the 75 comparisons with stable target dissections. Adding local CpG changed overall error by +0.059 points.

In the independent lens study, frozen local-CpG predictions gave 10.859 percentage points of mean absolute error across 38 genes. Predicting equal changes gave 4.328. [Focused Figure 6](output/manuscripts/CpG/timing_extension/lens_transfer.pdf) shows the comparison.

### Figures and data

[Expanded research edition](output/manuscripts/CpG_exon_prediction_full.pdf) · [Supplementary figures](output/manuscripts/CpG/supplementary_figures.pdf) · [Supplementary data index](output/manuscripts/CpG/supplementary_data.html) · [Source tables](output/manuscripts/CpG/timing_extension/source_data/) · [Methods and reproduction guide](output/manuscripts/CpG/timing_extension/README.md)

The calendar-locked panel of 105 genes and the independent lens analysis can be checked with the [33-table offline reproduction](output/manuscripts/CpG/timing_extension/source_data/calendar_locked/README.md). The [exon crosswalk and liver protocol](output/manuscripts/CpG/timing_extension/README.md#exon-sequence-context-and-a-matched-age-liver-comparison) includes the scored and unmatched events.

### Reproduce the focused benchmark

From the repository root, run these commands to reconstruct the specimen comparisons, refit the paired gene bootstrap and render the vector figures. See the [reproduction guide](output/manuscripts/CpG/timing_extension/README.md) for the inputs and tables.

```cmd
cd /d "output/manuscripts/CpG/timing_extension"
python -B code/shared_age_benchmark.py
python -B code/refit_gene_bootstrap.py
python -B code/benchmark_figures.py
```

To typeset the main paper from its editable LaTeX source and deposited vector figures, run the following commands in Command Prompt from the repository root. This edition uses LuaLaTeX with Times New Roman or the TeX Gyre Termes fallback.

```cmd
cd /d "output/manuscripts/CpG/timing_extension"
lualatex -halt-on-error focused_article.tex
lualatex -halt-on-error focused_article.tex
```
