"""Fig. 1: what HYPER-P changes against the conventional forcing (EMO-1 in the Po and
Rhine, CHIRPS in the Tugela), daily discharge 2007-2022 at about 1 km.
  (a) basin-mean annual precipitation 2007-2022 of both forcings on the model grid
  (b) bias ratio beta per gauge of the four references (Default: uncalibrated,
      Q-cal: calibrated on discharge alone), gauges evaluated by all four runs
  (c) gauge-wise change in daily KGE, Q-cal HYPER-P minus Q-cal EMO-1/CHIRPS
      (qcalH - qcalE): distribution, median with the bootstrap 95 % interval and the
      Benjamini-Hochberg adjusted Wilcoxon p (all 150 contrasts)

Inputs:  data/basins/kge_gauges_window_1km.csv,
         delta_kge_significance_1km.csv; data/basins/precip_basin_annual.csv
Outputs: output/figures/fig01_forcing_water_balance.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-27
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from eofo import common as C

DLIM = (-0.8, 0.8)
REFS = [("exp10", "EMO/CHIRPS", False), ("exp30", "EO", False),
        ("qcalE", "EMO/CHIRPS", True), ("qcalH", "EO", True)]

C.apply_house_style()
g = C.load_gauges()
p = C.load_proc("precip_basin_annual.csv")
p = p[(p.year >= 2007) & (p.year <= 2022)].groupby(["basin", "forcing"]).p_mm.mean()

fig, axes = plt.subplots(1, 3, figsize=(C.WIDTH, 2.9), gridspec_kw=dict(width_ratios=[0.8, 1.35, 1.0]))

# (a) precipitation
ax = axes[0]
for j, basin in enumerate(C.BASINS):
    conv, eo = p.loc[(basin, "EMO/CHIRPS")], p.loc[(basin, "EO")]
    ax.bar(j - 0.19, conv, 0.36, color=C.COLOR_CONV, alpha=0.85, lw=0)
    ax.bar(j + 0.19, eo, 0.36, color=C.COLOR_EO, alpha=0.85, lw=0)
    ax.text(j - 0.19, conv / 2, C.forcing_name("EMO/CHIRPS", basin), rotation=90, ha="center", va="center",
            fontsize=5.6, color="white")
    ax.text(j + 0.19, eo / 2, "HYPER-P", rotation=90, ha="center", va="center", fontsize=5.6, color="white")
    ax.text(j + 0.19, eo + 25, f"+{100 * (eo / conv - 1):.0f} %", ha="center", va="bottom", fontsize=C.FONT_SMALL)
ax.set_xticks(range(3))
ax.set_xticklabels([C.BASIN_LABEL[b] for b in C.BASINS])
ax.set_ylim(0, 1450)
ax.set_ylabel("Mean annual precipitation (mm yr$^{-1}$)")
C.hgrid(ax)
C.panel_title(ax, "a", "Precipitation 2007–2022")

# (b) bias ratio of the references
ax = axes[1]
x, ticks = 0, []
for basin in C.BASINS:
    st = C.common_stations(g, [e for e, _, _ in REFS], basin)
    b = g[(g.basin == basin) & g.station.isin(st)]
    start = x
    for e, forcing, filled in REFS:
        v = np.clip(b[b.experiment == e].kge_beta.dropna(), 0, 2)
        col = C.FORCING_COLOR[forcing]
        C.boxplot(ax, v, x, col, filled=filled, width=0.7)
        x += 1
    ticks.append((start + x - 1) / 2)
    x += 0.8
ax.axhline(1, color=C.INK, lw=0.6, ls="--")
ax.set_ylim(0, 2.15)
ax.set_yticks(np.arange(0, 2.01, 0.25))
ax.set_xticks(ticks)
ax.set_xticklabels([C.BASIN_LABEL[b] for b in C.BASINS])
ax.set_ylabel(r"Bias ratio $\beta = \mu_{sim} / \mu_{obs}$")
C.hgrid(ax)
C.panel_title(ax, "b", "Discharge volume of the references")

# (c) forcing effect after discharge calibration
ax = axes[2]
for j, basin in enumerate(C.BASINS):
    d = C.paired(g, "qcalH", "qcalE", basin).d
    s = C.stats_bh(g, "qcalH", "qcalE", basin)
    v = np.clip(d, *DLIM)
    vp = ax.violinplot(v, positions=[j], widths=0.75, showextrema=False, points=200)
    for body in vp["bodies"]:
        body.set_facecolor(C.COLOR_EO)
        body.set_edgecolor("none")
        body.set_alpha(0.22)
    q1, q3 = np.percentile(d, [25, 75])
    ax.plot([j, j], [q1, q3], color=C.COLOR_EO, lw=3.2, solid_capstyle="butt")
    sig = s["p_bh"] < 0.05
    ax.errorbar(j + 0.22, s["median"], yerr=[[s["median"] - s["med_lo"]], [s["med_hi"] - s["median"]]],
                fmt="D", ms=3.6, color=C.INK, mfc=C.INK if sig else "white", mec=C.INK, capsize=2, lw=0.8, zorder=5)
    ax.text(j, 1.06, f"{s['median']:+.3f}".replace("-", "−") + f"\n{C.p_text(s['p_bh'], 'p$_{BH}$')}",
            ha="center", va="top", fontsize=5.6, color=C.INK2)
ax.axhspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0, zorder=0)
ax.axhline(0, color=C.INK, lw=0.6)
ax.set_xlim(-0.6, 2.6)
ax.set_ylim(DLIM[0], 1.08)
ax.set_yticks(np.arange(-0.8, 0.81, 0.2))
ax.set_xticks(range(3))
ax.set_xticklabels([C.BASIN_LABEL[b] for b in C.BASINS])
ax.set_ylabel("ΔKGE, Q-cal (H − E)")
C.hgrid(ax)
C.panel_title(ax, "c", "Q-cal runs: forcing effect on KGE")

handles = [Patch(facecolor="white", edgecolor=C.COLOR_CONV, hatch="//////", label="Default (E)"),
           Patch(facecolor="white", edgecolor=C.COLOR_EO, hatch="//////", label="Default (H)"),
           Patch(facecolor=C.COLOR_CONV, alpha=0.5, edgecolor=C.COLOR_CONV, label="Q-cal (E)"),
           Patch(facecolor=C.COLOR_EO, alpha=0.5, edgecolor=C.COLOR_EO, label="Q-cal (H)"),
           Line2D([], [], ls="", marker="D", ms=3.6, color=C.INK, label="median, 95 % CI (filled: p$_{BH}$ < 0.05)"),
           Line2D([], [], color=C.COLOR_EO, lw=3.2, label="interquartile range"),
           Patch(facecolor=C.COLOR_SAME, alpha=0.6, label="±0.10")]
fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.02), columnspacing=1.0)
fig.tight_layout(rect=(0, 0.11, 1, 1), w_pad=1.2)
C.save_figure(fig, "fig01_forcing_water_balance")
