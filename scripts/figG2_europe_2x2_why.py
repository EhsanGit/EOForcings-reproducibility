"""Purpose: why HYPER-P or EMO-1 gives the better discharge (Europe 2x2 full runs, 2007-2022).
  (a) catchment precipitation, HYPER-P / EMO-1 (SCC gauge catchments, 2007-2022)
  (b) observed runoff / EMO-1 precipitation (runoff coefficient; > 1 is physically impossible,
      i.e. EMO-1 precipitation too low)
  (c) dKGE (H - E, mean of both parameter sets) against the precipitation ratio, coloured by
      the class of figG1 (a)
  (d) dKGE by snowfall fraction (share of precipitation on days with EMO-1 tavg < 0 C)
Maps as figG1 (eofo/europe_map.py); discrete colour bars as tall as the map box.

Fig. F1 of the manuscript (fig:europe_why).

Inputs:  data/europe/gauge_metrics_full.csv (pipeline/europe_2x2/analyse_full_allgauges.py;
         all gauges with >= 730 observed days in 2007-2022)
Outputs: output/figures/figG2_why.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-11-23
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap

from eofo import common as C
from eofo import maps as M
from eofo import europe_map as E
from eofo.paths import data_file

CLS_COL = {"HYPER-P": C.COLOR_EO, "EMO-1": C.COLOR_CONV, "no clear difference": "#c8c8c8",
           "one parameter set only": "#DDCC77", "opposite by parameters": "#6e6e6e"}
CLS_LAB = {"HYPER-P": "HYPER-P better", "EMO-1": "EMO-1 better", "no clear difference": "No clear difference",
           "one parameter set only": "Better under one parameter set only",
           "opposite by parameters": "Opposite under the two parameter sets"}

# rigid layout (inches): two map boxes on top (as figG1), two plots below
LEFT, GAP, RIGHT = 0.30, 0.95, 0.62
BOX_W = (C.WIDTH - LEFT - GAP - RIGHT) / 2
BOX_H = BOX_W / E.ASPECT
TOP, VGAP, PLOT_H, BOTTOM = 0.22, 0.62, 1.75, 0.95
HEIGHT = TOP + BOX_H + VGAP + PLOT_H + BOTTOM


def map_box(col):
    return [(LEFT + col * (BOX_W + GAP)) / C.WIDTH, (BOTTOM + PLOT_H + VGAP) / HEIGHT, BOX_W / C.WIDTH, BOX_H / HEIGHT]


def plot_box(col):
    return [(LEFT + 0.12 + col * (BOX_W + GAP)) / C.WIDTH, BOTTOM / HEIGHT, (BOX_W - 0.12) / C.WIDTH, PLOT_H / HEIGHT]


def discrete(name, levels, lo=0.04, hi=0.96, mid=None):
    cols = plt.get_cmap(name)(np.linspace(lo, hi, len(levels) + 1))
    inner = list(cols[1:-1])
    if mid is not None:
        inner[mid] = C.COLOR_SAME
    cmap = ListedColormap(inner)
    cmap.set_under(cols[0]); cmap.set_over(cols[-1])
    return cmap, BoundaryNorm(levels, cmap.N)


def dots(ax, d, v, cmap, norm, key):
    p = d.reindex(key(d).sort_values().index)
    ax.scatter(p.lon, p.lat, c=p[v], cmap=cmap, norm=norm, s=4.2, lw=0.15, ec=C.INK, transform=M.PC, zorder=6)


C.apply_house_style()
d = pd.read_csv(data_file("europe", "gauge_metrics_full.csv")).dropna(subset=["P_ratio_H_E", "RC_E"])
d["dmean"] = (d.dkge_p61 + d.dkge_p68) / 2
fig = plt.figure(figsize=(C.WIDTH, HEIGHT))

# (a) precipitation ratio
ax = fig.add_axes(map_box(0), projection=E.PROJ)
E.europe(ax)
lev = [0.8, 0.9, 0.95, 1.05, 1.1, 1.2, 1.3, 1.5]
cmap, norm = discrete("BrBG", lev, mid=3)
dots(ax, d, "P_ratio_H_E", cmap, norm, lambda x: abs(np.log(x.P_ratio_H_E)))
C.panel_title(ax, "a", "Catchment precipitation, HYPER-P / EMO-1", fontsize=C.FONT)
E.corner(ax, f"n = {len(d)}\nmedian {d.P_ratio_H_E.median():.2f}", 0.03, 0.97, "left", "top")
cb = M.colorbar_right(fig, ax, plt.cm.ScalarMappable(norm=norm, cmap=cmap), lev,
                      "ratio (green: HYPER-P wetter)", width=0.014, pad=0.01, extend="both")
cb.ax.set_yticklabels([f"{v:.2f}" for v in lev])

# (b) runoff coefficient with EMO-1
ax = fig.add_axes(map_box(1), projection=E.PROJ)
E.europe(ax)
lev = [0.2, 0.4, 0.6, 0.8, 0.9, 1.0, 1.2]
cols = plt.get_cmap("YlGnBu")(np.linspace(0.1, 0.75, 5))
cmap = ListedColormap(list(cols) + ["#f4a582"]); cmap.set_under(plt.get_cmap("YlGnBu")(0.02)); cmap.set_over("#b2182b")
norm = BoundaryNorm(lev, cmap.N)
dots(ax, d, "RC_E", cmap, norm, lambda x: x.RC_E)
C.panel_title(ax, "b", "Observed runoff / EMO-1 precipitation", fontsize=C.FONT)
E.corner(ax, f"> 0.9: {(d.RC_E > 0.9).mean():.0%} of gauges\n> 1.0: {(d.RC_E > 1).mean():.0%}", 0.03, 0.97, "left", "top")
cb = M.colorbar_right(fig, ax, plt.cm.ScalarMappable(norm=norm, cmap=cmap), lev,
                      "runoff coefficient (> 1: precipitation too low)", width=0.014, pad=0.01, extend="both")

# (c) dKGE vs precipitation ratio
ax = fig.add_axes(plot_box(0))
for c in ["no clear difference", "one parameter set only", "opposite by parameters", "EMO-1", "HYPER-P"]:
    s = d[d.cls == c]
    ax.scatter(s.P_ratio_H_E, s.dmean, s=4, c=CLS_COL[c], lw=0.15, ec=C.INK, label=CLS_LAB[c], zorder=3)
ax.set_xscale("log")
ax.set_xticks([0.7, 0.8, 1, 1.25, 1.5, 2]); ax.set_xticklabels(["0.7", "0.8", "1", "1.25", "1.5", "2"])
ax.minorticks_off()
ax.set_xlim(0.65, 2.2); ax.set_ylim(-0.8, 0.8)
ax.axhline(0, color=C.INK2, lw=0.5); ax.axvline(1, color=C.INK2, lw=0.5, ls=":")
C.hgrid(ax)
rho = d[["P_ratio_H_E", "dmean"]].corr(method="spearman").iloc[0, 1]
ax.set_xlabel("Catchment precipitation, HYPER-P / EMO-1")
ax.set_ylabel(E.minus("ΔKGE (HYPER-P - EMO-1)"))
ax.text(0.03, 0.97, E.minus(f"Spearman ρ = {rho:+.2f}"), transform=ax.transAxes, ha="left", va="top", fontsize=5.6)
C.panel_title(ax, "c", "Better product follows the wetter product", fontsize=C.FONT)
ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.2), ncol=2, fontsize=C.FONT_SMALL - 0.6, markerscale=1.8,
          handletextpad=0.3, columnspacing=0.8, labelspacing=0.3, borderaxespad=0)

# (d) dKGE by snowfall fraction
ax = fig.add_axes(plot_box(1))
edges = [0, 0.05, 0.1, 0.2, 0.3, 1.0]
labs = ["< 5", "5–10", "10–20", "20–30", "> 30"]
d["sc"] = pd.cut(d.snow, edges, labels=labs, include_lowest=True)
for i, l in enumerate(labs):
    s = d[d.sc == l]
    C.boxplot(ax, s.dmean.values, i, C.MUTED, filled=True)
    ax.text(i, 0.74, f"n {len(s)}", ha="center", va="top", fontsize=5.0, color=C.INK2)
    hp, ep = (s.cls == "HYPER-P").mean(), (s.cls == "EMO-1").mean()
    ax.text(i, -0.78, f"{hp:.0%}", ha="center", va="bottom", fontsize=5.2, color=C.COLOR_EO)
    ax.text(i, -0.88, f"{ep:.0%}", ha="center", va="bottom", fontsize=5.2, color=C.COLOR_CONV)
ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs)
ax.set_xlim(-0.6, len(labs) - 0.4); ax.set_ylim(-0.9, 0.8)
ax.axhline(0, color=C.INK2, lw=0.5)
C.hgrid(ax)
ax.set_xlabel("Snowfall fraction of precipitation (%)")
ax.set_ylabel(E.minus("ΔKGE (HYPER-P - EMO-1)"))
ax.text(1.0, -0.2, "coloured numbers: share of gauges where HYPER-P / EMO-1 is better under both parameter sets",
        transform=ax.transAxes, ha="right", va="top", fontsize=5.0, color=C.INK2)
C.panel_title(ax, "d", "HYPER-P gains where snow matters", fontsize=C.FONT)

C.save_figure(fig, "figG2_why")
