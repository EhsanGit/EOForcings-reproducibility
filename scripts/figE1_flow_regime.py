"""Fig. E1: seasonal and flow-regime skill of daily discharge (2007-2022, about
1 km) for the reference runs (Default, Q-cal) and for the SM+ET run of each
objective family (SPAEF-SM+ET, SPAEF-SM+ET+Q, PD-SM+ET, PD-SM+ET+Q), both forcings:
  (a-c) median KGE per season (DJF, MAM, JJA, SON) and over all days
  (d-f) median biases of the flow duration curve (Yilmaz et al., 2008): high-flow
        volume (FHV, top 2 %) and slope of the mid-segment (FMS, 20-70 %), the
        linear bias of the low-flow volume (BLV, bottom 30 %, low_flow_bias.py) and
        the Richards-Baker flashiness index (RB, simulated / observed - 1, in %)
Medians below -0.58 (Tugela, JJA) are drawn at the lower edge. The bias axis is
linear between -100 and 100 % and logarithmic above (low-flow volume up to 861 %).
Gauges evaluated by every run shown.

Inputs:  data/basins/flow_regime_gauges_1km.csv, low_flow_gauges_1km.csv
Outputs: output/figures/figE1_flow_regime.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from eofo import common as C

RUNS = ["exp10", "exp30", "qcalE", "qcalH", "exp34", "exp38", "exp54", "exp58", "exp44", "exp48", "exp64", "exp68"]
SEAS = ["all", "djf", "mam", "jja", "son"]
SIGS = [("fhv", "FHV"), ("fms", "FMS"), ("blv", "BLV"), ("rb", "RB")]
MARK = {"reference": "s", "SPAEF": "o", "PD": "^"}
YL_SIG = (-100, 2000)


def style(e):
    group, forcing, targets, obj = C.DESIGN[e]
    col = C.FORCING_COLOR[forcing]
    m = MARK["reference" if group == "reference" else obj]
    filled = group == "with Q" or (group == "reference" and targets == "Q")
    return col, m, filled


C.apply_house_style()
f = C.load_proc("flow_regime_gauges_1km.csv").merge(C.load_proc("low_flow_gauges_1km.csv"),
                                                    on=["experiment", "basin", "station"], how="left")
f["rb"] = 100 * (f.rb_sim / f.rb_obs - 1)
f["kge_all"] = f.kge
fig, axes = plt.subplots(2, 3, figsize=(C.WIDTH, 5.0), sharey="row")
off = np.linspace(-0.36, 0.36, len(RUNS))
for j, basin in enumerate(C.BASINS):
    st = C.common_stations(f, RUNS, basin)
    b = f[(f.basin == basin) & f.station.isin(st)]
    ax, bx = axes[0, j], axes[1, j]
    for k, e in enumerate(RUNS):
        col, m, filled = style(e)
        be = b[b.experiment == e]
        y = [np.clip(be[f"kge_{s}"].median(), -0.58, 0.9) for s in SEAS]
        ax.plot(np.arange(len(SEAS)) + off[k], y, m, color=col, ms=3.4, mfc=col if filled else "white", mew=0.7)
        y2 = [np.clip(be[s].median(), *YL_SIG) for s, _ in SIGS]
        bx.plot(np.arange(len(SIGS)) + off[k], y2, m, color=col, ms=3.4, mfc=col if filled else "white", mew=0.7)
    for i in range(1, len(SEAS)):
        ax.axvline(i - 0.5, color=C.GRIDLINE, lw=0.4)
    for i in range(1, len(SIGS)):
        bx.axvline(i - 0.5, color=C.GRIDLINE, lw=0.4)
    ax.set_xticks(range(len(SEAS)))
    ax.set_xticklabels(["all days"] + [C.SEASON_LABEL[s] for s in SEAS[1:]])
    ax.set_ylim(-0.6, 0.9)
    ax.axhline(0, color=C.MUTED, lw=0.5)
    bx.set_xticks(range(len(SIGS)))
    bx.set_xticklabels([t for _, t in SIGS])
    bx.set_yscale("symlog", linthresh=100, linscale=2.0)
    bx.set_ylim(*YL_SIG)
    bx.set_yticks([-100, -50, 0, 50, 100, 300, 1000])
    bx.set_yticklabels(["−100", "−50", "0", "50", "100", "300", "1000"])
    bx.yaxis.set_minor_locator(plt.NullLocator())
    bx.axhline(0, color=C.INK, lw=0.6)
    for a_ in (ax, bx):
        C.hgrid(a_)
    C.panel_title(ax, "abc"[j], C.BASIN_LABEL[basin])
    C.panel_title(bx, "def"[j])
axes[0, 0].set_ylabel("Median daily KGE")
axes[1, 0].set_ylabel("Median bias (%)")
handles = [Line2D([], [], ls="", marker="s", mfc="white", mec=C.INK2, label="Default"),
           Line2D([], [], ls="", marker="s", mfc=C.INK2, mec=C.INK2, label="Q-cal"),
           Line2D([], [], ls="", marker="o", mfc="white", mec=C.INK2, label="SPAEF-SM+ET"),
           Line2D([], [], ls="", marker="^", mfc="white", mec=C.INK2, label="PD-SM+ET"),
           Line2D([], [], ls="", marker="o", mfc=C.INK2, mec=C.INK2, label="filled: + Q"),
           Line2D([], [], ls="", marker="s", mfc=C.COLOR_EO, mec=C.COLOR_EO, label="HYPER-P (H)"),
           Line2D([], [], ls="", marker="s", mfc=C.COLOR_CONV, mec=C.COLOR_CONV, label="EMO-1/CHIRPS (E)")]
fig.legend(handles=handles, loc="lower center", ncol=7, bbox_to_anchor=(0.5, -0.01), columnspacing=0.9)
fig.tight_layout(rect=(0, 0.04, 1, 1))
C.save_figure(fig, "figE1_flow_regime")
