"""Fig. 2: forcing effect in the four reference runs (Default: exp10 and exp30
uncalibrated; Q-cal: qcalE and qcalH, calibrated on discharge only (_qcal.py)), daily discharge 2007-2022 at about
1 km. (a-c) Empirical distributions of KGE per basin (KGE below -1 drawn at -1);
(d, e) correlation r and variability ratio alpha (raw ratio, so that the direction
of the error shows). The bias ratio beta of the same runs is in Fig. 1b
(fig01_forcing_water_balance.py). Only gauges evaluated by all four runs.

Inputs:  data/basins/kge_gauges_window_1km.csv
Outputs: output/figures/fig02_reference_runs.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from eofo import common as C

LO = -1.0
STYLE = {"exp10": (C.COLOR_CONV, "--"), "exp30": (C.COLOR_EO, "--"),
         "qcalE": (C.COLOR_CONV, "-"), "qcalH": (C.COLOR_EO, "-")}
COMPONENTS = [("kge_r", "Correlation $r$", (0.0, 1.0), None),
              ("kge_alpha", "Variability ratio $\\alpha$", (0.0, 2.0), 1.0)]

C.apply_house_style()
g = C.load_gauges()
fig = plt.figure(figsize=(C.WIDTH, 4.6))
gs = fig.add_gridspec(2, 6)
top = [fig.add_subplot(gs[0, 2 * j:2 * j + 2]) for j in range(3)]
bottom = [fig.add_subplot(gs[1, 0:3]), fig.add_subplot(gs[1, 3:6])]
letters = iter("abcde")
for j, basin in enumerate(C.BASINS):
    st = C.common_stations(g, C.REFERENCES, basin)
    b = g[(g.basin == basin) & g.station.isin(st)]
    ax = top[j]
    for e in C.REFERENCES:
        col, ls = STYLE[e]
        v, _ = C.clip_low(b[b.experiment == e].kge, LO)
        x, y = C.ecdf(v)
        ax.step(x, y, where="post", color=col, ls=ls, lw=1.1)
        ax.plot(np.median(v), 0.5, "o", color=col, ms=3.2, mfc="white" if ls == "--" else col, zorder=5)
    ax.axhline(0.5, color=C.MUTED, lw=0.4, ls=":")
    ax.set_xlim(LO, 1.0); ax.set_ylim(0, 1)
    ax.set_xlabel("Daily KGE")
    if j == 0:
        ax.set_ylabel("Share of gauges")
    C.hgrid(ax)
    C.panel_title(ax, next(letters), C.BASIN_LABEL[basin])

for k, (col_name, title, ylim, ideal) in enumerate(COMPONENTS):
    ax = bottom[k]
    x, ticks = 0, []
    for basin in C.BASINS:
        st = C.common_stations(g, C.REFERENCES, basin)
        b = g[(g.basin == basin) & g.station.isin(st)]
        start = x
        for e in C.REFERENCES:
            v = np.clip(b[b.experiment == e][col_name].dropna(), *ylim)
            col, ls = STYLE[e]
            C.boxplot(ax, v, x, col, filled=(ls == "-"), width=0.7)
            x += 1
        ticks.append((start + x - 1) / 2)
        x += 0.8
    if ideal is not None:
        ax.axhline(ideal, color=C.INK, lw=0.6, ls="--")
    ax.set_ylim(*ylim)
    ax.set_xticks(ticks)
    ax.set_xticklabels([C.BASIN_LABEL[b] for b in C.BASINS])
    C.hgrid(ax)
    C.panel_title(ax, next(letters), title)
handles = [Line2D([], [], color=C.COLOR_CONV, ls="--", label="Default (E)"),
           Line2D([], [], color=C.COLOR_EO, ls="--", label="Default (H)"),
           Line2D([], [], color=C.COLOR_CONV, ls="-", label="Q-cal (E)"),
           Line2D([], [], color=C.COLOR_EO, ls="-", label="Q-cal (H)")]
fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.04, 1, 1), h_pad=1.2)
C.save_figure(fig, "fig02_reference_runs")
