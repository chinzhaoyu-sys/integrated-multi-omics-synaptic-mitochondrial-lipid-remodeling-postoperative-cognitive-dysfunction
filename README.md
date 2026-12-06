# Analysis code for postoperative cognitive dysfunction in aged mice

Code for the results reported in manuscript version `2612060821`. The workflows use local study files and write their results to a separate output directory.

| Results | Code and required inputs |
| --- | --- |
| Regional and serum protein comparisons and PCA (Figures 2–5) | [Protein comparisons](supplemental/protein_validation/README.md) |
| Spatial protein pathway enrichment, pathway displays, and the serum protein heatmap (Figures 2–5) | [R source excerpts used for these results](analysis_r/README.md) |
| Behaviour, Western blots and RT-qPCR (Figure 1 and Supplementary Figures 4–6) | [Targeted assays](supplemental/protein_validation/README.md) |
| Serum lipid comparisons, class scores, candidate effects, paired cross-omics associations, screening counts and KEGG enrichment (Figure 6 and Supplementary material 3) | [Lipids and cross-omics](supplemental/lipid/README.md) |
| Drawing the five screening counts in Figure 6F | [Figure 6F source and input columns](figure_source/README.md) |

Install the Python analysis dependencies with `python -m pip install -r requirements.txt`. The linked guides specify when supplementary tables suffice and when individual sample measurements or pathway memberships are required. The workflows reproduce the numerical results; original trajectories, blots and microscopy images are experimental inputs.
