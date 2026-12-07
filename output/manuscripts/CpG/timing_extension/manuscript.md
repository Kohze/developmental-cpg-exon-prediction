# Does local CpG methylation improve developmental exon-inclusion predictions beyond earlier RNA?

<span class="authors"><span class="name">Robin Gounder</span><sup>1</sup>, <span class="name">Samuel Schmidt</span><sup>1,2</sup></span>  
<sup>1</sup>Vaionex Corporation · <sup>2</sup>Cornell University  
Correspondence: [robin@vaionex.com](mailto:robin@vaionex.com)  
7 December 2026

## Abstract

We tested whether a local CpG measurement improves prediction of how exon inclusion changes between developing mouse tissues. We compared the same exon, tissue pair and interval using earlier RNA alone and earlier RNA plus local methylation. Model weights were learned in ENCODE with the test gene held out. Across 654 comparisons in 97 genes, mean absolute error against an independent RNA series was 7.260 percentage points for earlier RNA and 7.322 after adding local methylation. The paired change was +0.062 points (95% gene-bootstrap interval −0.003 to +0.136). Four genes improved by at least half a percentage point and four worsened by that amount. At *Tmem184b*, the same tissue ordering recurred in two RNA series, yet a 25.5-point gain in protection at the nominated site in limb coincided with exon inclusion below 7%. Bulk local CpG measurements added little predictive information on average under this forecasting rule.

**Keywords** <span class="keywords">DNA methylation, CpG, alternative splicing, exon inclusion, mouse development, RNA sequencing, prediction error</span>.

## Developmental prediction

Local methylation can be relevant to exon recognition, yet an association in one tissue supplies little information about how accurately that association transfers to another. The distinction matters in developing organs, where cell populations, prior gene activity and methylation change together. Single-cell measurements established associations between methylation and cassette inclusion within differentiation systems. Fetal mouse maps supply a complementary test in which the target is the difference between two tissues’ changes over the same developmental interval. [Single-cell methylation and exon usage](https://doi.org/10.1186/s13059-019-1644-0) · [Mouse fetal methylome](https://doi.org/10.1038/s41586-020-2119-x)

## Predicting a tissue difference

For each cassette and pair of tissues, the target was the difference between their changes in exon inclusion during one developmental interval. A positive target means that inclusion increased more, or fell less, in the second listed tissue. The RNA baseline used the same tissue contrast from the preceding ENCODE interval. The local model also used the change in bisulfite protection at the nominated CpG during the target interval, scaled using its discovery calibration. This tests transfer to an independent RNA measurement when contemporaneous DNA is available. Operational prediction using only information available before the interval would require a separate evaluation. We evaluated both models against the same target in the independent developmental RNA series. Across the wider set of 1,036 comparisons in 106 genes, local methylation predicted which tissue showed the greater RNA change in 47.9% of gene-balanced comparisons. The two RNA series agreed in 65.9%. Requiring measurements from the preceding interval yielded the 654 comparisons used for the principal test.

## Error relative to a preceding RNA measurement

The same frozen, leave-gene-out coefficients were scored against the independent RNA outcome for each comparison. Figure 1a aligns the RNA-only baseline and the paired effect of adding CpG for each comparison. Lower error indicates a closer prediction ([Figure 1](frozen_errors.pdf)). Adding the CpG term improved mean error for 43 of 97 genes, left two unchanged and increased error for 52. The median gene-level difference was +0.014 percentage points. At a descriptive half-point threshold, four genes improved and four worsened. At one percentage point, none improved and one worsened. Removing any one gene retained the sign of the aggregate change. Removing any one of the six evaluable forecast intervals from scoring gave differences of +0.052 to +0.070 points. Both omission analyses keep the learned coefficients fixed. Their ranges describe influence on the reported mean.

| Tissue comparison | Genes | Distinct contrasts | Prior RNA error (pp) | Prior RNA and CpG error (pp) |
|---|---:|---:|---:|---:|
| Forebrain and hindbrain | 46 | 160 | 6.376 | 6.479 |
| Forebrain and midbrain | 55 | 192 | 5.498 | 5.562 |
| Hindbrain and midbrain | 37 | 163 | 4.809 | 4.784 |
| Forebrain and liver | 39 | 41 | 9.732 | 9.740 |
| Hindbrain and liver | 28 | 48 | 11.335 | 11.284 |
| Liver and midbrain | 30 | 50 | 11.131 | 11.135 |

Baseline error varied twofold across individual tissue comparisons. Scoring all brain-only comparisons together gave a +0.072-point change (515 contrasts, 96 genes, 95% bootstrap interval +0.008 to +0.149). Brain–liver comparisons gave −0.013 points (139 contrasts, 47 genes, interval −0.120 to +0.093). Individual tissue pairs use different sets of genes, and an event may occur in multiple strata. Restricting to the same 46 genes in both strata gave a between-stratum difference in added error of +0.027 points (95% paired gene-bootstrap interval −0.109 to +0.163). The baseline varied by tissue comparison, while the shared genes provided little evidence for a difference in the incremental value of the local predictor.

## Attribution of external prediction error

Adding the local predictor can also change the weight fitted to preceding RNA. We separated these two changes using four fixed forecasts for each feature row. The first uses the RNA-only weight, the second changes only the RNA weight to the value in the local model, the third adds the fitted local term to the RNA-only forecast, and the fourth makes both changes. For each component we averaged its marginal change in absolute error in the two possible orders of addition. Their sum recovers the original local-minus-RNA error for every row and for each of the 97 genes after the same step, tissue-pair and exon averaging.

Changing the RNA weight contributed +0.0116 points to mean external error (95% paired gene-bootstrap interval −0.0204 to +0.0424). Adding the methylation predictor contributed +0.0504 points (−0.0117 to +0.1225). Their sum was +0.0620 points ([Figure 2](measurement_figure.pdf)). In 94 of 97 held-gene fits the selected local coefficient was 0.05; two fitted zero and one fitted 0.10. The separately trained distant model selected zero methylation weight for every gene and reproduced the RNA-only errors. The distant fit therefore anchors the behavior of this fitting rule but supplies no estimate of the effect of imposing a nonzero distant coefficient.

## Does finer coefficient fitting uncover a useful signal?

The nominal step of 0.05 placed most local coefficients at the first positive value and all distant coefficients at zero. We therefore repeated the entire leave-gene-out fit on a 0.01 grid over the same signed range. The outcome in the independent study remained reserved for scoring. The refitted RNA-only baseline was 7.264 points. All 97 local coefficients were positive (0.01 to 0.08) and 75 distant coefficients were nonzero (range −0.02 to +0.03 across all folds).

| Weight increment | Added feature | Change in mean external error (pp) | Paired 95% interval (pp) |
|---|---|---:|---|
| 0.05 | Local | +0.062 | −0.003 to +0.136 |
| 0.05 | Distant | 0.000 | 0.000 to 0.000 |
| 0.01 | Local | +0.084 | +0.021 to +0.153 |
| 0.01 | Distant | +0.024 | +0.006 to +0.045 |

Each change uses the RNA-only baseline fitted at the same increment. Finer fitting increased external error for both features. The distant zero in the primary model depended on grid resolution. The pointwise intervals condition on the fitted rules and the same 97 genes, tissues and stages. Both grids support the conclusion that these local features did not improve average prediction in the external series.

## An exon-level interpretation

At E13.5 the hindbrain–forebrain difference at *Tmem184b* was 26.9 points in ENCODE and 16.8 in the second RNA series. The observed mean threshold crossing occurred one sampled age later in forebrain. Read-count uncertainty allows an E13.5 forebrain crossing in both series. Holding the CpG and RNA criteria fixed in limb gave a 25.5-point increase in protection at 6.65% exon inclusion. This combination limits how precisely a tissue-level CpG threshold can date an exon transition. A second site distinguished sorted progenitors from neurons in two cortical cohorts, providing a concrete route by which tissue composition could contribute.

## Statistical analysis and interpretation

The original screen covered gene bodies and 50 kb on either side. Each feature had its own discovery DNA-to-RNA scaling, using the target exon’s discovery RNA change. Distant controls were on another chromosome and matched the discovery context. The leave-gene-out step addresses the weights used to combine predictors for a previously characterized exon. It does not evaluate de novo prediction for an uncharacterized gene. Training of the combination weights used the ENCODE outcome for the other 96 genes. Coefficients were searched independently over −1 to +1 in 0.05 increments to minimize gene-balanced absolute error. Equal-error fits preferred smaller squared coefficients and then a smaller absolute CpG weight. The independent RNA outcome was used only for scoring in this comparison. For each candidate feature, the RNA-only prediction used its training-derived weight on the preceding RNA measurement. The combined prediction also used the training-derived weight on the local methylation forecast. Errors were absolute differences from the corresponding external RNA contrast, expressed in percentage points. Feature rows were first averaged within gene, event, tissue pair and interval. The successive averages over intervals, tissue pairs and events gave one value per gene. The two models were compared on the same eligible rows. A paired bootstrap sampled gene differences 10,000 times. Its interval conditions on the fitted weights, available tissues and developmental stages. The tissue pairs, adjoining intervals and features are dependent.

Bulk bisulfite signal combines measurements from different cell populations and does not separate 5mC from 5hmC. The prediction errors quantify transfer across the observed tissues and stages. Their biological interpretation is limited by uncertain embryo-level linkage between assays.

## Data and code availability

The fitted coefficients, gene-level errors, analysis code and expanded methods are available at  
[https://github.com/Kohze/developmental-cpg-exon-prediction](https://github.com/Kohze/developmental-cpg-exon-prediction). The source tables identify each gene, exon, tissue pair and developmental interval.

Data resources include the [independent developmental RNA series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100685) and the [ENCODE fetal methylome study](https://www.nature.com/articles/s41586-020-2119-x).

## References

1. Linker SM, Urban L, Clark SJ et al. Combined single-cell profiling of expression and DNA methylation reveals splicing regulation and heterogeneity. *Genome Biology* **20**, 30 (2019). [Publication](https://doi.org/10.1186/s13059-019-1644-0)

2. He Y, Hariharan M, Gorkin DU et al. Spatiotemporal DNA methylome dynamics of the developing mouse fetus. *Nature* **583**, 752–759 (2020). [Publication](https://doi.org/10.1038/s41586-020-2119-x) · [Additional developmental RNA-seq libraries, GSE100685](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100685)
