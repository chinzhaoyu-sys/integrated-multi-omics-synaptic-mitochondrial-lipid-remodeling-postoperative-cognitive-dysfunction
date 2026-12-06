# Revised serum lipid and cross-omics analyses

`reproduce_lipid.py` is supplemental code written for the revised analyses. It computes the values underlying Figure 6 and the lipid KEGG table. It does not redraw the assembled figure. The program reads local files supplied by the researcher; no measurements or sample matrices are distributed here.

## Run

Requires Python 3.10 or newer with NumPy, SciPy and openpyxl. The verification environment used Python 3.12, NumPy 2.3.5, SciPy 1.18.1 and openpyxl 3.1.5.

```sh
python reproduce_lipid.py --lipid-table "Supplementary material3.xlsx" --out results
```

Use a new or empty output directory. The workbook alone supplies the lipid abundances and protein-module scores for panels A–E, the serum lipid count for panel F, and the published counts for the 40 KEGG pathways with hits. To obtain all five panel F counts, add `--spatial-table "Supplementary material1.xlsx" --serum-table "Supplementary material2.xlsx"`.

| Output | Calculation |
| --- | --- |
| 6A scores and variance | Select lipids using the panel B criteria. Center and scale their linear abundances to unit sample variance across the 12 animals, then apply SVD. Orient each component so its largest absolute loading is positive. |
| 6B all lipids and heatmap | Compare linear abundances by two-sided Welch tests after setting missing entries to zero. Select P ≤ 0.05 and absolute log2(AS/control mean ratio) > 1. If a group mean is zero, add half that feature's minimum positive abundance to both means. Heatmap values use log2 abundance after replacing nonpositive values by the feature-specific half-minimum, then feature-wise z-scores. The sensitivity columns repeat the comparison with available observations only (at least two per group). Unavailable estimates are recorded as NaN. |
| 6C class effects and scores | For each of eight classes, average its constituent lipids' log2 z-scores per animal and compare class scores by two-sided Welch test. Report Cliff's delta (AS minus control) and 95% within-group percentile bootstrap intervals. |
| 6D candidate effects | Serum LPC(22:6) is evaluated individually: log2 ratio of arithmetic means, bootstrap interval, two-sided Welch P. With `--frontal-log2`, also compute the frontal Sptan1 mean ratio on back-transformed abundances, bootstrap interval and two-sided equal-variance Student P on the processed log2 scale. The bootstrap stream for C and D uses NumPy seed 20261112 and 10,000 resamples per comparison. |
| 6E correlations | Pair by animal identifier. Center each protein-module and lipid-class score within group on the matched animals, then calculate Spearman's rho and its ordinary two-sided asymptotic P. BH adjustment uses all 32 tests together. Serum pairs include 12 animals; the CA1–serum pairs include six. |
| 6F screening counts | Spatial: count published Student P ≤ 0.05 by region. Serum proteins: count rows with BH-adjusted P < 0.05 and FC > 1.2 or FC < 1/1.2 (fold-change alternatives applied together), excluding `Excluded_contaminant` records. Serum lipids: count Welch P ≤ 0.05; this bar has no additional FC threshold. |
| KEGG | One-sided hypergeometric over-representation, counting each feature once per pathway; Bonferroni adjustment across the 108 tested pathways. The default mode recomputes P from the submitted counts. |

## Additional inputs for upstream calculations

- **Sptan1:** `--frontal-log2` takes a CSV of processed log2 spatial protein abundances. The row identifier column (`Feature_ID` or the first column) must contain `P16546_Sptan1`; the frontal columns must retain the six original region-suffixed sample IDs. Summary FC/P alone cannot recover the bootstrap interval.
- **Protein modules:** the default uses the workbook's published `Module_scores`. To reconstruct and compare those scores to their published values, supply `--module-members` (CSV: `Module`, `Measured_features`, semicolon-separated protein identifiers), `--serum-linear` (CSV: `pro` or first-column identifiers, linear serum abundances), and `--ca1-log2` (CSV: `Feature_ID` or first-column identifiers, processed log2 paired CA1 abundances). Samples are columns with the published animal IDs. For each module the calculation uses feature-wise sample-SD z-scores across the corresponding animals and averages these scores. Serum protein input is log2 transformed. Paired CA1 here is the first cohort, distinct from the regional series in panels D/F.
- **KEGG membership:** to recompute pathway hits independently, supply `--kegg-mapping` (CSV: `Index`, `kegg_map`; one row for every measured feature, unmapped rows included) and `--kegg-catalog` (CSV: `ko_ID`, `Kegg_pathway`; the original 108-pathway test family). The test denominators count lipids with any KEGG mapping. The full run includes pathways with zero selected hits and lists contributing feature IDs. The submitted 40-row summary by itself does not identify all members or the 68 zero-hit pathways.

The code starts at processed abundances. It does not extract chromatograms or identify lipids from instrument files. Panel F's protein counts are recalculated from the supplied differential-result tables; this script does not infer the original protein tests from those tables.
