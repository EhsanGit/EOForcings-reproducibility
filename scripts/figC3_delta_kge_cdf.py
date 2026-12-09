"""Fig. S1 of the Supplement: empirical distributions of the paired dKGE of every EO-target experiment
against its reference (Default without Q, Q-cal with Q, same forcing), one row
per family and one column per basin; line style = targets, colour = forcing.

Inputs:  data/basins/kge_gauges_window_1km.csv
Outputs: output/figures/figC3_delta_kge_cdf.png / .pdf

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

LS = {"SM": "-", "ET": "--", "SM+ET": ":"}
XL = (-0.8, 0.5)

C.apply_house_style()
g = C.load_gauges()
fig, axes = plt.subplots(4, 3, figsize=(C.WIDTH, 7.6), sharex=True, sharey=True)
for i, (title, dec, _, withq) in enumerate(C.FAMILIES):
    for j, basin in enumerate(C.BASINS):
        ax = axes[i, j]
        for forcing in ("EO", "EMO/CHIRPS"):
            for dig in C.TARGET_DIGITS[forcing]:
                e = f"exp{dec}{dig}"
                d = C.paired(g, e, C.reference_of(e), basin)
                x, y = C.ecdf(np.clip(d.d, *XL))
                ax.step(x, y, where="post", color=C.FORCING_COLOR[forcing], ls=LS[C.TARGET_SHORT[dig]], lw=1.0)
        ax.axvspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0)
        ax.axvline(0, color=C.INK, lw=0.6)
        ax.axhline(0.5, color=C.MUTED, lw=0.4, ls=":")
        ax.set_xlim(*XL); ax.set_ylim(0, 1)
        C.hgrid(ax)
        C.panel_title(ax, "abcdefghijkl"[3 * i + j], C.BASIN_LABEL[basin] if i == 0 else "",
                      fontweight="bold" if i == 0 else None)
        if j == 2:      # family name once per row, at the right
            ax.text(1.04, 0.5, title, transform=ax.transAxes, rotation=270, ha="left", va="center",
                    fontsize=C.FONT, fontweight="bold")
        if j == 0:
            ax.set_ylabel("Share of gauges")
        if i == 3:
            ax.set_xlabel("ΔKGE (run − reference)")
handles = [Line2D([], [], color=C.COLOR_EO, label="HYPER-P (H)"),
           Line2D([], [], color=C.COLOR_CONV, label="EMO-1/CHIRPS (E)")] + [
    Line2D([], [], color=C.MUTED, ls=ls, label=t) for t, ls in LS.items()]
fig.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.025, 1, 1))
C.save_figure(fig, "figC3_delta_kge_cdf")
