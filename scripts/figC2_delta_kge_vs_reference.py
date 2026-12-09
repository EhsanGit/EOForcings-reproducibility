"""Fig. C2: paired change in daily discharge KGE (2007-2022, about 1 km) of every
EO-target experiment against the reference with the same forcing
  without Q (SPAEF, PD):         HYPER-P -> Default (exp30), EMO-1/CHIRPS -> Default (exp10)
  with Q    (SPAEF + Q, PD + Q): HYPER-P -> Q-cal (qcalH),  EMO-1/CHIRPS -> Q-cal (qcalE)
Runs are labelled by their targets under the family header; the forcing is the colour.
One row per basin: box plots of the gauge-wise dKGE; above each box the shares of
gauges better / worse by more than 0.10 (stacked bar) and a marker that is filled
when the Benjamini-Hochberg adjusted Wilcoxon p < 0.05 (all 150 contrasts,
significance_analysis.py).

Inputs:  data/basins/kge_gauges_window_1km.csv,
         delta_kge_significance_1km.csv
Outputs: output/figures/figC2_delta_kge_vs_reference.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from eofo import common as C

YLIM = (-0.8, 0.6)
BAR0, BARH = 0.62, 0.36   # position and height of the better/same/worse bars (data units)

C.apply_house_style()
g = C.load_gauges()
fig, axes = plt.subplots(3, 1, figsize=(C.WIDTH, 7.6), sharex=True)
for i, (ax, basin) in enumerate(zip(axes, C.BASINS)):
    x, ticks, labels = 0, [], []
    for fi, (title, dec, _, withq) in enumerate(C.FAMILIES):
        start = x
        for forcing in ("EO", "EMO/CHIRPS"):
            for dig in C.TARGET_DIGITS[forcing]:
                e = f"exp{dec}{dig}"
                ref = C.reference_of(e)
                d = C.paired(g, e, ref, basin)
                s = C.stats_bh(g, e, ref, basin)
                v, _ = C.clip_low(d.d, YLIM[0])
                col = C.FORCING_COLOR[forcing]
                C.boxplot(ax, v, x, col)
                w = 0.62
                yb = BAR0
                for share, c in ((s["worse"], C.COLOR_WORSE), (1 - s["worse"] - s["better"], C.COLOR_SAME),
                                 (s["better"], C.COLOR_BETTER)):
                    ax.bar(x, share * BARH, bottom=yb, width=w, color=c, lw=0, clip_on=False)
                    yb += share * BARH
                ax.plot(x, BAR0 + BARH + 0.07, "o", ms=3.4, mec=col, mfc=col if s["p_bh"] < 0.05 else "white",
                        mew=0.8, clip_on=False)
                ticks.append(x)
                labels.append(C.TARGET_SHORT[dig])
                x += 1
        if i == 0:
            ax.text((start + x - 1) / 2, BAR0 + BARH + 0.32, title, ha="center", va="bottom",
                    fontsize=C.FONT, color=C.INK2)
        if fi < len(C.FAMILIES) - 1:
            ax.axvline(x, color=C.MUTED, lw=0.5)
        x += 1
    ax.axhspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0, zorder=0)
    ax.axhline(0, color=C.INK, lw=0.6)
    ax.set_ylim(*YLIM)
    ax.set_ylabel("ΔKGE")
    C.hgrid(ax)
    C.panel_title(ax, "abc"[i], C.BASIN_LABEL[basin], pad=40)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, rotation=90)
handles = [Patch(facecolor=C.COLOR_EO, alpha=0.5, edgecolor=C.COLOR_EO, label="HYPER-P (H)"),
           Patch(facecolor=C.COLOR_CONV, alpha=0.5, edgecolor=C.COLOR_CONV, label="EMO-1/CHIRPS (E)"),
           Patch(facecolor=C.COLOR_BETTER, label="better (ΔKGE > 0.10)"),
           Patch(facecolor=C.COLOR_SAME, label="same"),
           Patch(facecolor=C.COLOR_WORSE, label="worse (ΔKGE < −0.10)"),
           Line2D([], [], ls="", marker="o", mfc=C.MUTED, mec=C.MUTED, label="p$_{BH}$ < 0.05"),
           Line2D([], [], ls="", marker="o", mfc="white", mec=C.MUTED, label="p$_{BH}$ ≥ 0.05")]
fig.legend(handles=handles, loc="lower center", ncol=7, bbox_to_anchor=(0.5, -0.01), columnspacing=0.8)
fig.tight_layout(rect=(0, 0.02, 1, 1), h_pad=3.0)
C.save_figure(fig, "figC2_delta_kge_vs_reference")
