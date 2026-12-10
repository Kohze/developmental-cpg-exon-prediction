# Calendar-locked nomination, four-specimen calibration and independent lens transfer

`python -B verify_release.py` rebuilds and compares 33 numerical tables in a temporary directory, including both site windows, the fixed RNA baseline, the independent lens analysis and its specimen and strand sensitivities. The run uses the compact files in this directory and does not download the original sequencing archives. Run commands below from this directory. The working release was verified with Python 3.11, NumPy 1.26 and pandas 2.0. Matplotlib produces the figures. NetworkX and pyarrow are also needed for site nomination from the original fetal methylation files.

The fetal and atlas design notes record the choices made before inspecting the independent RNA targets. The full annotation is supplied without expression-based flags. Each NumPy archive contains the cassette event IDs, specimen accessions and integer counts in event × route × specimen order. The routes are left inclusion, right inclusion and direct bypass. Biological RNA accession and WGBS file mappings are deposited. The atlas download URLs and SHA-256 hashes are in the parent directory's `organ_atlas_inputs.tsv`. The two recount archives were checked against 14,230 archived event/specimen combinations.

From this directory, the following commands recalculate the RNA nomination, absolute errors, signed coefficient fits, matched-pair attribution and Figure 5 from the deposited measurements. Use Python 3.11 with NumPy, pandas, matplotlib and NetworkX. The external RNA targets are from ERP108893 in the early-nomination test and from GSE100685 in the four-specimen test. All reported uncertainty is conditional on the observed tissues and developmental ages.

```text
python -B nominate.py
python -B forecast.py
python -B calendar_refits.py
python -B atlas_pairing.py
python -B independent_tissue_audit.py
python -B atlas_route_support.py
python -B fixed_rna.py
python -B proximal.py --score-only
python -B fixed_rna.py --source proximal
python -B locked_figure.py --out ../..
python -B lens_score.py
python -B lens_stability.py
python -B lens_figure.py --out ../..
```

`early_cpg_nominees.tsv` contains every RNA nominee, the number of observable and passing sites and the four specimen depths and methylation measurements at the selected site. The columns p0, p1, p2 and p3 correspond to accessions sorted within E11.5 then E12.5 of the discovery tissue. `early_disjoint_pairs.tsv` records the selected control pairing. The signed DNA-to-RNA coefficient is rna_delta / delta. `selected_site_measurements.tsv.gz` preserves missing depth-qualified site measurements. Earlier-DNA eligibility does not use target-end DNA or fetal target RNA. `calendar_folds.tsv` counts all anatomically mappable scoring rows before the stable-dissection restriction. The comparison and refit tables identify their own denominators.

The `proximal` directory reports the post hoc restriction to the cassette exon and its 250-bp flanks, clipped to its flanking annotated splice junctions. Its nomination retained 63 genes with a qualified local site and 34 with a matched distant partner. Use `proximal.py` in the original workspace to repeat the nomination and scoring from raw DNA dyads. `python -B fixed_rna.py --source proximal` reproduces the fixed-RNA-weight comparison from its compact tables.

To re-extract from the original archives, `fetch_fetal.py` downloads the four fetal RNA files. Running `nominate.py` then re-extracts counts instead of reading the compact archive. `atlas_counts.py` and `atlas_counts.py --all` reconstruct the two atlas count archives from the original four files. The original workspace places those files in `analysis_cache/kidney_recount3_ERP108893` at its root. `sites.py` repeats the early CpG scan and matching in the original workspace from the ENCODE dyad parquet cache prepared by `analysis/tissue_switches/all_switches_wgbs_index.py`. That converter merges reference and complementary strand coverage at the same CpG. The ENCODE source URL, accession and MD5 for every required DNA file appear in `fetal_dna_specimens.tsv`. The unreduced genome-wide archives are external inputs. The compact count and site tables suffice to score the reported rules.

## Independent lens DNA and RNA

The [lens design note](LENS_DESIGN.md) specifies the frozen sites, direction, eligibility rules and fetal coefficient fit. Independently generated lens WGBS and RNA come from [GSE213901](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213901) and [GSE113887](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113887). Both assays cover E14.5 and P0.5 in epithelium and fiber. Positive target values indicate that the fiber change exceeded the epithelial change. Each reported error difference is the error of the named rule minus the comparator error.

- `lens_rna_observations.tsv.gz` holds both inclusion-route counts, bypass counts and per-library inclusion for 194 genes across the 24 deposited libraries. The 12 E14.5 and P0.5 libraries supply the target. Raw junction archives and SHA-256 values appear in `lens_rna_inputs.tsv`.
- `lens_dna_observations.tsv.gz` holds all 2,328 site/preparation combinations with individual base values and missing calls. `lens_dna_inputs.tsv` supplies specimen metadata, original track URLs, file sizes and modification dates. `lens_requested_ranges.tsv.gz` records SHA-256 values for the exact compressed data blocks used. The percent-methylation tracks lack per-site read counts. `mm10_dyad_check.tsv` records the reference-sequence check for each of the 194 neighborhood and 34 exon-proximal nominated sites.
- `lens_denominators.tsv`, `lens_gene_predictions.tsv` and `lens_comparisons.tsv` give eligibility, individual predictions and paired differences. `lens_direction.tsv` gives sign concordance, counting ties as half a success. `lens_common_sites.tsv` compares strand summaries on identical genes and resamples the 34 observed pairs. `lens_leave_one_specimen.tsv` drops one DNA or RNA preparation while keeping the original reference-cytosine panel and requiring two remaining observed preparations in each cell.
- To re-extract from the original archives, install requests and pybigtools 0.3.0. Run `python -B lens_fetch.py --part rna` and `python -B lens_score.py --recount-rna` to remeasure the RNA junctions and compare against the deposit. Run `python -B lens_indexed.py` to retrieve full-resolution BigWig data ranges from GEO, then `python -B lens_confirm.py` to independently decode every coordinate and materialize the merged DNA observations. Re-run the score, stability and plotting commands above. The raw range cache lives in the platform's temporary directory under `cpg-lens-byte-cache`. No site or weight is selected using lens outcomes. The original workspace additionally supports `python -B reference_check.py` with its indexed GRCm38 FASTA.
