"""Fig. 4: the two spatial objective functions and the cost of the calibrations.
  (a) trade-off between discharge and EO targets for the 36 pairs of PD and SPAEF
      calibrations with the same forcing, targets and use of Q (5x - 3x, 6x - 4x):
      x = PD - SPAEF in the agreement with the EO target the run was calibrated on
          (median monthly SPAEF of soil moisture for SM, of evapotranspiration for ET,
          the mean of both for SM+ET; eo_target_skill.py)
      y = median gauge-wise PD - SPAEF change in daily KGE of discharge (2007-2022);
      filled: with Q, open: without Q; colour: forcing; marker: basin
  (b) median CPU time per calibration (500 DDS iterations, EVE cluster) for the
      discharge-only references at 1 km (Q-cal: exp23, exp27; the Rhine H Q-cal exp40 at 0.0625 deg is left out
      of (b) and (c), so the Rhine Q-cal bar is exp27 alone), the EO-only and the
      EO+Q calibrations at about 1 km (as Table 'tab:cost' of the manuscript)
  (c) DDS convergence: share of the total improvement of the objective,
      (OF_0 - OF_i) / (OF_0 - OF_end), median and interquartile range over the
      calibrations of each family; dots mark the median iteration at which 95 % is
      reached (iter_95 in calibration_cost.csv)

Inputs:  data/basins/kge_gauges_window_1km.csv, delta_kge_significance_1km.csv;
         data/basins/eo_target_skill_1km.csv, calibration_cost.csv, dds_traces.csv
Outputs: output/figures/fig04_objective_tradeoff_cost.png / .pdf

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

MARK = {"po": "o", "rhine": "s", "tugela": "^"}
FAMILY = [("Q-cal", "#a6a6a6", "--"), ("EO only", "#6e6e6e", ":"), ("EO+Q", "#1a1a1a", "-")]
BASIN_SHADE = {"po": "#3d3d3d", "rhine": "#8c8c8c", "tugela": "#cfcfcf"}
FAMILY_TEXT = {"Q-cal": "Q-cal (1 km)", "EO only": "EO only (1 km)", "EO+Q": "EO+Q (1 km)"}


def family(e):
    if e in ("qcalH", "qcalE"):
        return "Q-cal"
    return "EO+Q" if e[3] in "46" else "EO only"


C.apply_house_style()
g = C.load_gauges()
eo = C.load_proc("eo_target_skill_1km.csv").set_index(["experiment", "basin", "variable"]).r_anom_cell_median
traces, cost = C.load_convergence()
cost = cost.copy()
cost["family"] = cost.experiment.map(family)
# Q-cal (H) in the Rhine is exp40 at 0.0625 deg: left out so that every Q-cal record is at 1 km
_q40 = lambda df: (df.experiment == "qcalH") & (df.basin == "rhine")
cost, traces = cost[~_q40(cost)], traces[~_q40(traces)]

fig, axes = plt.subplots(1, 3, figsize=(C.WIDTH, 2.85), gridspec_kw=dict(width_ratios=[1.25, 1.0, 1.0]))

# (a) trade-off scatter
ax = axes[0]
pairs = []
for basin in C.BASINS:
    for with_q, (pd_dec, sp_dec) in ((False, (5, 3)), (True, (6, 4))):
        for forcing in ("EO", "EMO/CHIRPS"):
            for dig in C.TARGET_DIGITS[forcing]:
                a, b = f"exp{pd_dec}{dig}", f"exp{sp_dec}{dig}"
                dsm = eo.loc[(a, basin, "sm")] - eo.loc[(b, basin, "sm")]
                det = eo.loc[(a, basin, "et")] - eo.loc[(b, basin, "et")]
                dx = {"SM": dsm, "ET": det, "SM+ET": (dsm + det) / 2}[C.TARGET_SHORT[dig]]
                dy = C.stats_bh(g, a, b, basin)["median"]
                pairs.append((dx, dy))
                col = C.FORCING_COLOR[forcing]
                ax.plot(dx, dy, MARK[basin], ms=4.0, color=col, mfc=col if with_q else "white", mew=0.8, zorder=4)
pairs = np.array(pairs)
ax.axhspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0, zorder=0)
ax.axhline(0, color=C.INK, lw=0.6)
ax.axvline(0, color=C.INK, lw=0.6)
ax.set_xlim(-0.42, 0.12)
ax.set_ylim(-0.6, 0.72)
left = pairs[:, 0] <= 0
up, down, right = (left & (pairs[:, 1] > 0)).sum(), (left & (pairs[:, 1] <= 0)).sum(), (~left).sum()
ax.text(0.115, 0.70, f"PD better for discharge,\nSPAEF better for targets ({up})", ha="right", va="top",
        fontsize=5.6, color=C.INK2, bbox=dict(fc="white", ec="none", pad=0.6), zorder=0.9)
ax.text(0.115, -0.58, f"SPAEF better\nfor both ({down})", ha="right", va="bottom", fontsize=5.6, color=C.INK2, bbox=dict(fc="white", ec="none", pad=0.6), zorder=0.9)
ax.text(0.06, -0.25, f"PD better\nfor targets\n({right if right else 'none'})", ha="center", va="center", fontsize=5.6, color=C.MUTED)
ax.set_xlabel("Δ anomaly correlation with the EO target (PD − SPAEF)")
ax.set_ylabel("Median ΔKGE of discharge (PD − SPAEF)")
C.hgrid(ax)
C.panel_title(ax, "a", "Objective functions: 36 pairs")

# (b) computational cost
ax = axes[1]
w = 0.26
for k, basin in enumerate(C.BASINS):
    for i, (fam, _, _) in enumerate(FAMILY):
        v = cost[(cost.family == fam) & (cost.basin == basin)].cpu_h.median()
        x = i + (k - 1) * w
        ax.bar(x, v, w * 0.92, color=BASIN_SHADE[basin], lw=0)
        ax.text(x, v * 1.12, f"{v:,.0f}", ha="center", va="bottom", fontsize=4.9, rotation=90, color=C.INK2)
ax.set_yscale("log")
ax.set_ylim(10, 2e5)
ax.set_xticks(range(len(FAMILY)))
ax.set_xticklabels([FAMILY_TEXT[f].replace(" (", "\n(") for f, _, _ in FAMILY])
ax.set_ylabel("Median CPU time per calibration (h)")
C.hgrid(ax)
C.panel_title(ax, "b", "Computational cost")
ax.legend(handles=[Patch(facecolor=BASIN_SHADE[b], label=C.BASIN_LABEL[b]) for b in C.BASINS],
          loc="upper left", fontsize=5.6, handlelength=1.0, ncol=3, columnspacing=0.8)

# (c) convergence
ax = axes[2]
it = np.arange(500)
for fam, col, ls in FAMILY:
    curves = []
    for (e, basin), d in traces.groupby(["experiment", "basin"]):
        if family(e) != fam:
            continue
        of = d.sort_values("iteration").of.to_numpy()[:500]
        if len(of) < 500 or of[0] == of[-1]:
            continue
        curves.append((of[0] - of) / (of[0] - of[-1]))
    cv = np.array(curves)
    q1, med, q3 = np.percentile(cv, [25, 50, 75], axis=0)
    ax.fill_between(it, q1, q3, color=col, alpha=0.15, lw=0)
    i95 = cost[cost.family == fam].iter_95.median()
    ax.plot(it, med, color=col, lw=1.2, ls=ls, label=f"{FAMILY_TEXT[fam]}, it$_{{95}}$ = {i95:.0f}")
    ax.plot(i95, 0.95, "o", ms=3.4, color=col, mec="white", mew=0.5, zorder=5)
ax.axhline(0.95, color=C.MUTED, lw=0.5, ls=":")
ax.set_xlim(0, 500)
ax.set_ylim(0, 1.02)
ax.set_xlabel("DDS iteration")
ax.set_ylabel("Share of the total improvement")
ax.legend(loc="lower right", fontsize=5.4, handlelength=2.0)
C.hgrid(ax)
C.panel_title(ax, "c", "Convergence of DDS")

handles = [Patch(facecolor=C.COLOR_EO, label="HYPER-P (H)"), Patch(facecolor=C.COLOR_CONV, label="EMO-1/CHIRPS (E)")]
handles += [Line2D([], [], ls="", marker=MARK[b], color=C.INK2, ms=3.8, label=C.BASIN_LABEL[b]) for b in C.BASINS]
handles += [Line2D([], [], ls="", marker="o", mfc=C.INK2, mec=C.INK2, ms=3.8, label="with Q"),
            Line2D([], [], ls="", marker="o", mfc="white", mec=C.INK2, ms=3.8, label="without Q"),
            Patch(facecolor=C.COLOR_SAME, alpha=0.6, label="±0.10")]
fig.legend(handles=handles, loc="lower center", ncol=8, bbox_to_anchor=(0.5, -0.02), columnspacing=1.0)
fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=1.0)
C.save_figure(fig, "fig04_objective_tradeoff_cost")
