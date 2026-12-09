"""Fig. D3: does a better fit to the EO targets cost discharge skill? For every
EO-target experiment, the change in agreement with its calibration target(s)
against the reference with the same forcing (median monthly SPAEF; mean of SM
and ET for the SM+ET runs) against the median paired dKGE of discharge. Marker:
circle SPAEF, triangle PD; filled with Q, open without Q; colour = forcing.

Inputs:  data/basins/eo_target_skill_1km.csv, kge_component_change_1km.csv
Outputs: output/figures/figD3_target_discharge_tradeoff.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from eofo import common as C

VARS = {"SM": ["sm"], "ET": ["et"], "SM+ET": ["sm", "et"]}

C.apply_house_style()
eo = C.load_proc("eo_target_skill_1km.csv").set_index(["experiment", "basin", "variable"]).r_anom_cell_median
cc = C.load_proc("kge_component_change_1km.csv").set_index(["experiment", "reference", "basin"]).median_dkge
fig, axes = plt.subplots(1, 3, figsize=(C.WIDTH, 2.6), sharey=True)
for j, (ax, basin) in enumerate(zip(axes, C.BASINS)):
    for e in C.calibrated():
        group, forcing, targets, obj = C.DESIGN[e]
        ref = C.reference_of(e)
        vs = VARS[targets.replace("+Q", "")]
        dx = sum(eo.loc[(e, basin, v)] - eo.loc[(ref, basin, v)] for v in vs) / len(vs)
        dy = cc.loc[(e, ref, basin)]
        col = C.FORCING_COLOR[forcing]
        ax.plot(dx, dy, "o" if obj == "SPAEF" else "^", ms=4, mec=col, mew=0.8,
                mfc=col if group == "with Q" else "white")
    ax.axhline(0, color=C.INK, lw=0.6)
    ax.axvline(0, color=C.INK, lw=0.6)
    ax.axhspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0, zorder=0)
    ax.set_xlabel("Δ agreement with EO target(s)\n(anomaly correlation, run − reference)")
    C.hgrid(ax)
    C.panel_title(ax, "abc"[j], C.BASIN_LABEL[basin])
axes[0].set_ylabel("Median ΔKGE of discharge")
handles = [Line2D([], [], ls="", marker="o", mfc="white", mec=C.INK2, label="SPAEF"),
           Line2D([], [], ls="", marker="^", mfc="white", mec=C.INK2, label="PD"),
           Line2D([], [], ls="", marker="o", mfc=C.INK2, mec=C.INK2, label="with Q (filled)"),
           Line2D([], [], ls="", marker="s", mfc=C.COLOR_EO, mec=C.COLOR_EO, label="HYPER-P (H)"),
           Line2D([], [], ls="", marker="s", mfc=C.COLOR_CONV, mec=C.COLOR_CONV, label="EMO-1/CHIRPS (E)")]
fig.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.03))
fig.tight_layout(rect=(0, 0.08, 1, 1))
C.save_figure(fig, "figD3_target_discharge_tradeoff")
