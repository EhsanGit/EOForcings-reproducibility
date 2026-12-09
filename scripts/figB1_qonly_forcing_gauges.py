"""Fig. B1: forcing effect gauge by gauge. (a-c) Daily KGE of the Q-cal run with
HYPER-P (qcalH) against the Q-cal run with EMO-1/CHIRPS (qcalE), with the +-0.10
band; (d-f) distributions of the paired dKGE (HYPER-P - EMO-1/CHIRPS) of the
Default runs (exp30 - exp10) and of the Q-cal runs (qcalH - qcalE).
Median dKGE, shares and the 95 % bootstrap intervals from significance_analysis.py.

Inputs:  data/basins/kge_gauges_window_1km.csv, delta_kge_significance_1km.csv
Outputs: output/figures/figB1_qonly_forcing_gauges.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np

from eofo import common as C

LO = -1.0
PAIRS = [("exp30", "exp10", "Default (uncalibrated)", C.COLOR_REF, "--"),
         ("qcalH", "qcalE", "Q-cal", C.COLOR_EO, "-")]

C.apply_house_style()
g = C.load_gauges()
fig, axes = plt.subplots(2, 3, figsize=(C.WIDTH, 4.9))
for j, basin in enumerate(C.BASINS):
    ax = axes[0, j]
    d = C.paired(g, "qcalH", "qcalE", basin)
    s = C.stats_bh(g, "qcalH", "qcalE", basin)
    x, _ = C.clip_low(d.y, LO)
    y, _ = C.clip_low(d.x, LO)
    cls = np.where(d.d > C.TOLERANCE, C.COLOR_BETTER, np.where(d.d < -C.TOLERANCE, C.COLOR_WORSE, C.MUTED))
    ax.scatter(x, y, s=7, c=cls, alpha=0.8, lw=0.2, ec="white")
    ax.plot([LO, 1], [LO, 1], color=C.INK, lw=0.6)
    for o in (-C.TOLERANCE, C.TOLERANCE):
        ax.plot([LO, 1], [LO + o, 1 + o], color=C.MUTED, lw=0.5, ls="--")
    ax.set_xlim(LO, 1); ax.set_ylim(LO, 1); ax.set_aspect("equal")
    C.panel_title(ax, "abc"[j], C.BASIN_LABEL[basin])
    ax.set_xlabel("KGE, Q-cal (E)")
    if j == 0:
        ax.set_ylabel("KGE, Q-cal (H)")
    ax.text(0.03, 0.97, f"median ΔKGE {s['median']:+.3f} [{s['med_lo']:+.3f}, {s['med_hi']:+.3f}]\n"
                        f"better {100 * s['better']:.0f}%, worse {100 * s['worse']:.0f}%\n"
                        f"ΔKGE > 0: {100 * s['win']:.0f}% [{100 * s['win_lo']:.0f}, {100 * s['win_hi']:.0f}]\n"
                        f"{C.p_text(s['p_bh'], 'p$_{BH}$')}".replace("-", "−"),
            transform=ax.transAxes, va="top", fontsize=5.6,
            bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="none", alpha=0.85), zorder=0.9)
    ax = axes[1, j]
    for a, b, lab, col, ls in PAIRS:
        d = C.paired(g, a, b, basin)
        xx, yy = C.ecdf(np.clip(d.d, -0.8, 0.8))
        ax.step(xx, yy, where="post", color=col, ls=ls, lw=1.1, label=lab)
    ax.axvspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0)
    ax.axvline(0, color=C.INK, lw=0.6)
    ax.axhline(0.5, color=C.MUTED, lw=0.4, ls=":")
    ax.set_xlim(-0.8, 0.8); ax.set_ylim(0, 1)
    ax.set_xlabel("ΔKGE (H − E)")
    C.hgrid(ax)
    C.panel_title(ax, "def"[j])
    if j == 0:
        ax.set_ylabel("Share of gauges")
h, l = axes[1, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.04, 1, 1))
C.save_figure(fig, "figB1_qonly_forcing_gauges")
