import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
    "ps.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
})
CONTROL = "#4DBBD5"
AS = "#E64B35"
fig, ax = plt.subplots(figsize=(7.7, 4.4))
fig.subplots_adjust(left=.25, right=.96, bottom=.18, top=.94)
plot_rows = read_csv(table_path)
y = np.arange(len(plot_rows))
bars = ax.barh(y, [int(r["Count"]) for r in plot_rows], color=[AS] * 3 + [CONTROL] * 2, height=.62)
for j, row in enumerate(plot_rows):
    ax.text(int(row["Count"]) + 5, j, row["Count"], va="center", fontsize=9)
ax.set_yticks(y, [r["Dataset"] for r in plot_rows])
ax.invert_yaxis()
ax.set_xlim(0, 410)
ax.set_xlabel("Number of selected proteins or lipids")
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(labelsize=8)
assert [b.get_width() for b in bars] == [137, 336, 67, 256, 362]
panel_pdf = DIRS["figure"] / "Fig6F/Fig6F.pdf"
fig.savefig(panel_pdf)
fig.savefig(DIRS["figure"] / "Fig6F/Fig6F.png", dpi=300)
plt.close(fig)
