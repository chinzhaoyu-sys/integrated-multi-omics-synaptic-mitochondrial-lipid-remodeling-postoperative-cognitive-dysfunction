# Protein, behavior and targeted-assay reanalysis

These scripts reproduce the numerical results reported in the current manuscript from processed sample measurements. They require Python 3.10 or newer, NumPy, and SciPy 1.11 or newer.

## Spatial and serum proteomics (Figures 2–5)

```sh
python protein_comparisons.py spatial spatial_log2.csv ca1_groups.csv ca1_output
python protein_comparisons.py serum serum_linear.csv serum_groups.csv serum_output
```

Each run requires a CSV abundance matrix (one protein per row) and a CSV sample key with the columns `sample,group`. Sample IDs must match matrix column names; label the groups `Control` and `AS`. Extra matrix columns not named in the key are ignored. Provide an unused output directory. Column `protein_id` identifies the rows; use `--id-column` for a different header. Supply all tested proteins, including non-significant features.

| Dataset | Required scale and unit | Statistical procedure |
| --- | --- | --- |
| Spatial (Fig. 2 CA1, Fig. 3 anteromedial thalamic nucleus, Fig. 4 frontal cortex) | Processed log2 abundance, one sample per animal per region. Use a separate sample key for each region (3 animals per group). | Recover the gene as the portion after the first underscore in the historical identifier, or pass an explicit `--gene-column`. Preserve matrix row order, omit blank symbols and retain the first occurrence of each gene. Apply the two-sided equal-variance independent-samples Student t-test to the stored log2 values. FC is the ratio of **arithmetic means after back-transformation** to the linear scale (AS/Control). Select P ≤ 0.05; classify direction by FC, without an additional magnitude threshold. |
| Serum (Fig. 5) | Processed **linear** TMT protein abundances for 12 animals (6 per group). Use one channel per animal, excluding the duplicate technical measurement. Retain all 1,983 features for inference and multiplicity adjustment. | Calculate two-sided Welch P and AS/Control mean FC on the supplied scale. Apply BH to all 1,983 P values. Classify contaminant-marked IDs (historical prefix `contam_`) as `Excluded_contaminant` after BH. Select non-contaminants with BH-adjusted P < 0.05 and FC > 1.2 or FC < 1/1.2. |

`comparisons.csv` contains both FC and log2FC, the test P, serum BH P and the final class. For each dataset, PCA uses only the selected features on their supplied scale: center each feature across the samples, divide by its sample SD (n−1) and compute the SVD. Outputs are scores, loadings and variance percentages. The signs of principal components are arbitrary; this implementation makes the largest absolute loading positive. Some original layouts orient an axis the opposite way.

The same spatial comparisons provide the P values used in the representative G panels. Reference DEP counts (up/down): CA1 44/93; AM 270/66; frontal cortex 34/33; serum 101/155.

## Behavior, Western blots and RT-qPCR

```sh
python targeted_assays.py behavior behavior_endpoints.csv behavior_output
python targeted_assays.py wb tissue_densitometry.csv wb_output
python targeted_assays.py wb cell_densitometry.csv cells_output
python targeted_assays.py qpcr technical_ct.csv qpcr_output
```

Each input is a CSV with `endpoint,group,sample`, plus the columns below. An endpoint identifies one test (e.g. tissue plus gene or protein). Groups in the input use the codes `Control` and `AS`; for cell assays they stand for untreated and isoflurane-treated cultures. Supply identifiers for independent biological samples within each group. Group comparisons are unpaired.

| Mode | Additional columns | Test and display |
| --- | --- | --- |
| `behavior` (Fig. 1 numeric endpoints) | `value`; one recorded endpoint value per animal, 6 per group | Two-sided equal-variance Student t-test; observed mean per group, SEM and AS−Control mean difference with 95% pooled-t interval. Use the recorded occupancy percentage for Fig. 1H. Does not extract behavior from tracking video or trajectories. |
| `wb` (S4 and S6) | Lane-matched `target_gray,gapdh_gray` or an already verified `target_over_gapdh`; one lane per independent sample, 3 per group | Divide target by GAPDH, then apply a two-sided equal-variance Student t-test. Group bars use the arithmetic mean of the ratios and SEM. Do not pool two reductions of the same exposure as separate biological samples. |
| `qpcr` (S5) | `replicate,target_ct,gapdh_ct`; three unique technical-replicate labels per biological sample, 3 biological samples per group | Average target and GAPDH Ct separately within each biological sample. Test ΔCt (mean target Ct minus mean GAPDH Ct) using a two-sided equal-variance Student t-test. For display, divide each 2^(−ΔCt) by the control mean of 2^(−ΔCt). The bar is the mean of the treated biological values with SD, and the dotted line is the normalized control mean of one. |

Outputs are `statistics.csv` and `biological_values.csv`, with test results and per-sample values for each endpoint.

The published supplementary tables do not include all sample-level spatial or serum protein abundance matrices, behavioral observations, lane intensities or individual Ct records. Obtain suitable authorized input before running these analyses. A table of group effects and P values alone cannot reproduce sample PCA, individual points, or the underlying t-tests.
