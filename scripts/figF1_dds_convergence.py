"""Fig. S3 of the Supplement: convergence of the DDS calibrations (500 iterations): the share of the
total improvement of the objective reached after each iteration,
(OF_0 - OF_i) / (OF_0 - OF_end), for every calibration with a surviving
dds_results.out, one panel per basin; the thick line is the median over the
calibrations. Q-cal calibrations (exp23, exp27 at 1 km; Rhine H exp40) in grey.

Inputs:  data/basins/dds_traces.csv
Outputs: output/figures/figF1_dds_convergence.png / .pdf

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

C.apply_house_style()
t, _ = C.load_convergence()
fig, axes = plt.subplots(1, 3, figsize=(C.WIDTH, 2.5), sharey=True)
for j, (ax, basin) in enumerate(zip(axes, C.BASINS)):
    curves = []
    for e, d in t[t.basin == basin].groupby("experiment"):
        of = d.of.to_numpy()
        f = (of[0] - of) / (of[0] - of[-1]) if of[0] != of[-1] else np.ones_like(of)
        if e in ("qcalH", "qcalE"):
            col = C.COLOR_REF
        else:
            col = C.FORCING_COLOR[C.DESIGN[e][1]]
            if len(f) >= 500:
                curves.append(f[:500])
        ax.plot(d.iteration, f, color=col, lw=0.5, alpha=0.5)
    m = np.median(np.array(curves), axis=0)
    ax.plot(np.arange(500), m, color=C.INK, lw=1.4)
    for q in (0.9, 0.95):
        ax.axhline(q, color=C.MUTED, lw=0.4, ls=":")
    ax.axvline(200, color=C.MUTED, lw=0.5, ls="--")
    ax.set_xlim(0, 500); ax.set_ylim(0, 1.02)
    ax.set_xlabel("DDS iteration")
    C.hgrid(ax)
    C.panel_title(ax, "abc"[j], C.BASIN_LABEL[basin], fontweight="bold")
axes[0].set_ylabel("Share of the total improvement")
handles = [Line2D([], [], color=C.COLOR_EO, label="HYPER-P (H)"),
           Line2D([], [], color=C.COLOR_CONV, label="EMO-1/CHIRPS (E)"),
           Line2D([], [], color=C.COLOR_REF, label="Q-cal calibrations"),
           Line2D([], [], color=C.INK, lw=1.4, label="median of the EO-target calibrations")]
fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.03))
fig.tight_layout(rect=(0, 0.08, 1, 1))
C.save_figure(fig, "figF1_dds_convergence")
