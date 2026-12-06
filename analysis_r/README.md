# R code for the spatial pathway panels and serum heatmap

These excerpts preserve the bytes of the indicated lines from the authors’ R Markdown files. Line numbers are one-based and inclusive.

| Excerpt | Figure or result | Source file and lines |
| --- | --- | --- |
| `spatial_pathway_tests.R` | Mouse gene-set enrichment for higher- and lower-abundance proteins in CA1, AM and frontal cortex; the six corresponding enrichment sheets in Supplementary material 1 | `diff_enrich_analysis_sp.Rmd`, 66–76 |
| `spatial_pathway_panels.R` | Enrichment bars (2C, 3C, 4C) and protein–pathway chords (2D/E, 3D/F and 4D/E) | `diff_enrich_analysis_sp.Rmd`, 133–228 and 235–292 |
| `serum_heatmap.R` | Sample-wise abundance heatmap of acute inflammatory response and blood coagulation proteins (5E) | `diff_enrich_analysis_su_pro.Rmd`, 20–25 and 30–36 |

**Spatial pathways.** The enrichment excerpt uses the `Gene` column in six R data frames, `diff_ca1_up`, `diff_ca1_down`, `diff_am_up`, `diff_am_down`, `diff_fra_up` and `diff_fra_down`. It calls the study's `EnrichmentAnalysis.msigdbr` helper and returns one results table per input list. The plotting excerpt uses these six enrichment tables, the regional protein lists with `Gene` and `FC`, and the study's `CircoGenePath_full` and `PlotGOBar.updown` helpers. Those helper definitions are external to the supplied scripts. Re-execution of these calls requires access to the helpers and the corresponding gene-set library. For comparison with the reported enrichment, the six results tables are available in Supplementary material 1. The plotting calls also require RColorBrewer, ggplot2 and existing output directories `figure/circo/` and `figure/barplot/`. The resulting panels supply the pathway graphics in the composite figures; the protein interaction networks are separate panels.

**Serum heatmap.** Supply the study's serum abundance matrix as `mt_su_pro` with mouse gene symbols as row names, animals as columns, and the C then AS samples in Figure 5E order. The excerpt calls `pheatmap`, scales each row and preserves the supplied row and sample order. The plotted mouse `Serpinc1` row corresponds to `P32261_Serpinc1` in the serum matrix. The flagged `contam_sp_P01008_SERPINC1` is a separate identifier.
