"""Purpose: where HYPER-P or EMO-1 gives the better discharge over Europe (Europe 2x2 runs,
mHM 0.0625 deg, GRDC gauges with SCC). Two equal map boxes:
  (a) better product per gauge: a product counts as better only if it wins under both
      parameter sets (exp61, calibrated with HYPER-P; exp68, calibrated with EMO-1)
  (b) how much: dKGE = KGE(HYPER-P) - KGE(EMO-1), mean of the two parameter sets,
      discrete diverging scale (green: HYPER-P better, purple: EMO-1 better, grey: within +-0.05)
House style of the study (eofo/common.py): Helvetica at the printed size, page width,
bold panel letters, forcing colours (green HYPER-P, purple EMO-1), discrete colour bar as
tall as the map box. Map: Lambert azimuthal equal-area centred on Europe.

Fig. 5 of the manuscript (fig:europe).

Inputs:  data/europe/gauge_metrics_full.csv (pipeline/europe_2x2/analyse_full_allgauges.py;
         all gauges with >= 730 observed days in 2007-2022)
Outputs: output/figures/figG1_forcing_maps_full.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-11-23
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D

from eofo import common as C
from eofo import maps as M
from eofo import europe_map as E
from eofo.paths import data_file

# full runs 2007-2022 (the spin-up prototype of the analysis is not part of the manuscript)
STAGE = "full"

# classes of both analysis scripts -> label, colour, drawing order (later = on top)
CLASSES = {
    "HYPER-P": ("HYPER-P better", C.COLOR_EO, 4),
    "EMO-1": ("EMO-1 better", C.COLOR_CONV, 3),
    "tie": ("No clear difference", "#c8c8c8", 0),
    "no clear difference": ("No clear difference", "#c8c8c8", 0),
    "depends on parameters": ("Depends on parameter set", "#DDCC77", 1),
    "one parameter set only": ("Better under one parameter set only", "#DDCC77", 1),
    "opposite by parameters": ("Opposite under the two parameter sets", "#6e6e6e", 2),
}
LEVELS = [-0.5, -0.3, -0.2, -0.1, -0.05, 0.05, 0.1, 0.2, 0.3, 0.5]

PROJ, EXT, ASPECT = E.PROJ, E.EXT, E.ASPECT

# rigid layout (inches): two equal boxes, legend below (a), colour bar right of (b)
LEFT, GAP, RIGHT = 0.30, 0.22, 0.78
BOX_W = (C.WIDTH - LEFT - GAP - RIGHT) / 2
BOX_H = BOX_W / ASPECT
TOP, BOTTOM = 0.22, 0.66
HEIGHT = TOP + BOX_H + BOTTOM


def box(col):
    return [(LEFT + col * (BOX_W + GAP)) / C.WIDTH, BOTTOM / HEIGHT, BOX_W / C.WIDTH, BOX_H / HEIGHT]


europe, corner = E.europe, E.corner


C.apply_house_style()
# full runs: all gauges with >= 730 observed days (analyse_full_allgauges.py, 2026-12-04)
df = pd.read_csv(data_file("europe", "gauge_metrics_full.csv"))
df["dmean"] = (df.dkge_p61 + df.dkge_p68) / 2
n = len(df)

fig = plt.figure(figsize=(C.WIDTH, HEIGHT))

# (a) better product
ax = fig.add_axes(box(0), projection=PROJ)
europe(ax)
present = sorted(df.cls.unique(), key=lambda c: CLASSES[c][2])
for c in present:
    s = df[df.cls == c]
    ax.scatter(s.lon, s.lat, s=4.2, c=CLASSES[c][1], lw=0.15, ec=C.INK, transform=M.PC, zorder=5 + CLASSES[c][2])
C.panel_title(ax, "a", "Better product under both parameter sets", fontsize=C.FONT)
corner(ax, f"n = {n}", 0.03, 0.97, "left", "top")
order = ["HYPER-P", "EMO-1", "tie", "no clear difference", "depends on parameters", "one parameter set only",
         "opposite by parameters"]
handles = [Line2D([], [], ls="none", marker="o", ms=4.2, mfc=CLASSES[c][1], mec=C.INK, mew=0.3,
                  label=f"{CLASSES[c][0]} ({(df.cls == c).sum()}, {100 * (df.cls == c).mean():.0f} %)")
           for c in order if c in present]
# legend across both maps (three columns), so no empty space under (b)
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=((LEFT - 0.03) / C.WIDTH, (BOTTOM - 0.26) / HEIGHT), ncol=3,
           fontsize=C.FONT_SMALL - 0.3, handletextpad=0.3, columnspacing=1.2, labelspacing=0.4, borderaxespad=0, frameon=False)

# (b) how much
ax = fig.add_axes(box(1), projection=PROJ)
europe(ax)
cols = plt.get_cmap("PRGn")(np.linspace(0.04, 0.96, len(LEVELS) + 1))
cmap = ListedColormap(list(cols[1:5]) + [C.COLOR_SAME] + list(cols[6:-1]))
cmap.set_under(cols[0])
cmap.set_over(cols[-1])
norm = BoundaryNorm(LEVELS, cmap.N)
p = df.reindex(df.dmean.abs().sort_values().index)          # largest differences on top
ax.scatter(p.lon, p.lat, c=p.dmean, cmap=cmap, norm=norm, s=4.2, lw=0.15, ec=C.INK, transform=M.PC, zorder=6)
C.panel_title(ax, "b", "ΔKGE, mean of both parameter sets", fontsize=C.FONT)
corner(ax, f"n = {n}", 0.03, 0.97, "left", "top")
corner(ax, (f"median {df.dmean.median():+.2f}".replace("+0.00", "0.00").replace("-0.00", "0.00").replace("-", "−") + f"\nHYPER-P better by > 0.10: {100 * (df.dmean > 0.1).mean():.0f} %\n"
            f"EMO-1 better by > 0.10: {100 * (df.dmean < -0.1).mean():.0f} %"),
       0.97, 0.03, "right", "bottom")
cb = M.colorbar_right(fig, ax, plt.cm.ScalarMappable(norm=norm, cmap=cmap), LEVELS,
                      "ΔKGE = KGE(HYPER-P) − KGE(EMO-1)\n(green: HYPER-P better, purple: EMO-1 better)",
                      width=0.016, pad=0.012, extend="both")
cb.ax.set_yticklabels([f"{v:+.2f}".replace("-", "−") for v in LEVELS])
cb.ax.yaxis.label.set_linespacing(1.3)

C.save_figure(fig, f"figG1_forcing_maps_{STAGE}")
