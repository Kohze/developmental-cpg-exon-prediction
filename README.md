# Does local CpG methylation improve developmental exon-inclusion predictions beyond earlier RNA?

Robin Gounder¹, Samuel Schmidt¹˒²  
¹Vaionex Corporation  
²Cornell University  
Correspondence: [robin@vaionex.com](mailto:robin@vaionex.com)  
7 December 2026

[Read the paper](output/manuscripts/CpG/timing_extension/focused_article.pdf) · [Editable manuscript](output/manuscripts/CpG/timing_extension/manuscript.md) · [LaTeX source](output/manuscripts/CpG/timing_extension/focused_article.tex)

Across 654 tissue and developmental contrasts in 97 genes, adding a local CpG measurement to earlier RNA changed average external prediction error by +0.062 percentage points on the primary coefficient grid.

**Keywords** DNA methylation, CpG, alternative splicing, exon inclusion, mouse development, RNA sequencing, prediction error.

## Figures and data

[Expanded research edition](output/manuscripts/CpG/timing_extension/article.pdf) · [Supplementary figures](output/manuscripts/CpG/supplementary_figures.pdf) · [Supplementary data index](output/manuscripts/CpG/supplementary_data.html) · [Source tables](output/manuscripts/CpG/timing_extension/source_data/) · [Methods and reproduction guide](output/manuscripts/CpG/timing_extension/README.md)

## Reproduce the principal sensitivity analysis

From the repository root, with Python, NumPy and pandas installed, run the following command. It reads the deposited measurements and writes the derived tables in the source-data directory.

```cmd
python -B output/manuscripts/CpG/timing_extension/code/coefficient_grid.py
```

To typeset the main paper from its editable LaTeX source and deposited vector figures, run the following commands in Command Prompt from the repository root. This edition uses LuaLaTeX with Times New Roman or the TeX Gyre Termes fallback.

```cmd
cd /d "output/manuscripts/CpG/timing_extension"
lualatex -halt-on-error focused_article.tex
lualatex -halt-on-error focused_article.tex
```
