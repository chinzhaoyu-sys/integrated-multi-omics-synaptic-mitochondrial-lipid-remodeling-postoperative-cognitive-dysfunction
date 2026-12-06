# Figure 6F screening counts

`screening_counts.py` contains the Matplotlib drawing code used for panel F of the submitted Figure 6. The original imports, CSV reader and plotting statements are from `Fig6F_plot.py`, lines 6, 10, 20–23, 50–52 and 114–137. The input contains columns `Dataset` (axis label) and `Count` (integer bar width), in panel order. Font: Arial. Dependencies: NumPy and Matplotlib.

Run from the repository root, supplying the local panel source table and a new output directory:

```python
from pathlib import Path
import runpy

out = Path("figure-output")
(out / "Fig6F").mkdir(parents=True, exist_ok=False)
runpy.run_path("figure_source/screening_counts.py",
               init_globals={"table_path": Path("Tab6F.csv"), "DIRS": {"figure": out}})
```

The script writes a vector PDF and a 300-dpi PNG. When building the input from the lipid analysis output `6F_screening_counts.csv`, use the `selected` column as `Count`. The five corresponding axis labels in `Dataset` are `CA1`, `AM`, `Frontal cortex`, `Serum proteome`, and `Serum lipidome`.
