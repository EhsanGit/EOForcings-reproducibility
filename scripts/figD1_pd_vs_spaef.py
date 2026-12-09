"""Fig. D1: the two spatial objective functions compared for the same forcing and
targets (PD - SPAEF, e.g. PD-SM - SPAEF-SM without Q and PD-SM+Q - SPAEF-SM+Q
with Q; exp5x - exp3x and exp6x - exp4x). Runs are labelled by their targets; the
forcing is the colour.
  (a-c) gauge-wise change in daily discharge KGE (2007-2022, about 1 km); filled
        marker: Benjamini-Hochberg adjusted Wilcoxon p < 0.05 (all 150 contrasts);
        number: share of gauges where PD is better (%)
  (d-f) change in the agreement with the EO targets: median monthly SPAEF of soil
        moisture (2016-01 to 2022-09) and of evapotranspiration (2007-01 to 2021-12)
        against the round-robin calibration targets (eo_target_skill.py)

Inputs:  data/basins/kge_gauges_window_1km.csv,
         delta_kge_significance_1km.csv; data/basins/eo_target_skill_1km.csv
Outputs: output/figures/figD1_pd_vs_spaef.png / .pdf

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

YLIM = (-0.8, 1.0)
TGT = {"sm": ("SM", "#4d4d4d", ""), "et": ("ET", "#ffffff", "")}

C.apply_house_style()
g = C.load_gauges()
eo = C.load_proc("eo_target_skill_1km.csv").set_index(["experiment", "basin", "variable"]).r_anom_cell_median
fig, axes = plt.subplots(2, 3, figsize=(C.WIDTH, 5.4), sharey="row", gridspec_kw=dict(height_ratios=[1.25, 1]))
for j, basin in enumerate(C.BASINS):
    ax, bx = axes[0, j], axes[1, j]
    x, ticks, labels = 0, [], []
    for gi, (pd_dec, sp_dec, title) in enumerate(((5, 3, "without Q"), (6, 4, "with Q"))):
        start = x
        for forcing in ("EO", "EMO/CHIRPS"):
            for dig in C.TARGET_DIGITS[forcing]:
                a, b = f"exp{pd_dec}{dig}", f"exp{sp_dec}{dig}"
                d = C.paired(g, a, b, basin)
                s = C.stats_bh(g, a, b, basin)
                v, _ = C.clip_low(d.d, YLIM[0])
                col = C.FORCING_COLOR[forcing]
                C.boxplot(ax, v, x, col)
                tr = ax.get_xaxis_transform()
                ax.plot(x, 1.10, "o", ms=3.4, mec=col, mfc=col if s["p_bh"] < 0.05 else "white", mew=0.8,
                        transform=tr, clip_on=False)
                ax.text(x, 1.035, f"{100 * s['win']:.0f}", ha="center", va="center", fontsize=5.4, color=C.INK2,
                        transform=tr)
                for k, (var, (lab, fc, _)) in enumerate(TGT.items()):
                    dv = eo.loc[(a, basin, var)] - eo.loc[(b, basin, var)]
                    bx.bar(x + (k - 0.5) * 0.36, dv, width=0.34, color=fc, edgecolor=col, lw=0.7)
                ticks.append(x)
                labels.append(C.TARGET_SHORT[dig])
                x += 1
        ax.text((start + x - 1) / 2, -0.02, title, ha="center", va="top", fontsize=C.FONT, color=C.INK2,
                transform=ax.get_xaxis_transform())
        if gi == 0:
            ax.axvline(x, color=C.MUTED, lw=0.5)
            bx.axvline(x, color=C.MUTED, lw=0.5)
        x += 1
    for a_ in (ax, bx):
        a_.axhline(0, color=C.INK, lw=0.6)
        C.hgrid(a_)
    ax.axhspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0, zorder=0)
    ax.set_ylim(*YLIM)
    ax.set_xticks([])
    C.panel_title(ax, "abc"[j], C.BASIN_LABEL[basin], pad=22)
    C.panel_title(bx, "def"[j])
    bx.set_xticks(ticks)
    bx.set_xticklabels(labels, rotation=90)
    bx.set_ylim(-0.45, 0.15)
axes[0, 0].set_ylabel("ΔKGE of discharge (PD − SPAEF)")
axes[1, 0].set_ylabel("Δ agreement with EO target\n(anomaly correlation, PD run − SPAEF run)")
handles = [Patch(facecolor=C.COLOR_EO, alpha=0.5, edgecolor=C.COLOR_EO, label="HYPER-P (H)"),
           Patch(facecolor=C.COLOR_CONV, alpha=0.5, edgecolor=C.COLOR_CONV, label="EMO-1/CHIRPS (E)"),
           Line2D([], [], ls="", marker="o", mfc=C.MUTED, mec=C.MUTED, label="p$_{BH}$ < 0.05"),
           Line2D([], [], ls="", marker="o", mfc="white", mec=C.MUTED, label="p$_{BH}$ ≥ 0.05"),
           Patch(facecolor=TGT["sm"][1], edgecolor=C.INK2, label="soil moisture"),
           Patch(facecolor=TGT["et"][1], edgecolor=C.INK2, label="evapotranspiration")]
fig.legend(handles=handles, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.03, 1, 1), h_pad=1.0)
C.save_figure(fig, "figD1_pd_vs_spaef")
