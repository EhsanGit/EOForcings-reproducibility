"""Fig. 3: daily discharge KGE (2007-2022, about 1 km) of all 28 experiments, one
row per basin, grouped by family (references; SPAEF and PD, each without and
with Q) and coloured by precipitation forcing. Only gauges evaluated by every
experiment of the basin, so all boxes of a row share one gauge set. Runs are
named by their targets (the family header gives the objective and the use of Q);
the forcing is the colour. KGE below -1 is drawn at -1.

Inputs:  data/basins/kge_gauges_window_1km.csv
Outputs: output/figures/fig03_kge_boxplots.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from eofo import common as C

YMIN = -1.0
GROUPS = [("References", C.REFERENCES)]
for title, dec, _, _ in C.FAMILIES:
    GROUPS.append((title, [f"exp{dec}{d}" for d in C.TARGET_DIGITS["EO"] + C.TARGET_DIGITS["EMO/CHIRPS"]]))


def tick(exp):
    group, _, targets, _ = C.DESIGN[exp]
    if group == "reference":
        return C.run_name(exp)
    return targets.replace("+Q", "")


C.apply_house_style()
g = C.load_gauges()
fig, axes = plt.subplots(3, 1, figsize=(C.WIDTH, 6.6), sharex=True)
for i, (ax, basin) in enumerate(zip(axes, C.BASINS)):
    exps = [e for _, es in GROUPS for e in es]
    st = C.common_stations(g, exps, basin)
    b = g[(g.basin == basin) & g.station.isin(st)]
    pos, x = {}, 0
    for gi, (title, es) in enumerate(GROUPS):
        start = x
        for e in es:
            pos[e] = x
            x += 1
        if i == 0:
            ax.text((start + x - 1) / 2, 1.04, title, ha="center", va="bottom", fontsize=C.FONT,
                    color=C.INK2, transform=ax.get_xaxis_transform())
        if gi < len(GROUPS) - 1:
            ax.axvline(x, color=C.MUTED, lw=0.5)
        x += 1
    for e, xp in pos.items():
        v, _ = C.clip_low(b[b.experiment == e].kge.dropna(), YMIN)
        col = C.FORCING_COLOR[C.DESIGN[e][1]]
        uncal = C.DESIGN[e][0] == "reference" and C.DESIGN[e][2] == "-"
        C.boxplot(ax, v, xp, col, filled=not uncal)
    ax.axhline(0, color=C.MUTED, lw=0.5)
    ax.set_ylim(YMIN - 0.03, 1.0)
    ax.set_ylabel("Daily KGE")
    C.hgrid(ax)
    C.panel_title(ax, "abc"[i], C.BASIN_LABEL[basin], pad=19 if i == 0 else 4)
    ax.set_xticks(list(pos.values()))
    ax.set_xticklabels([tick(e) for e in pos], rotation=90)
handles = [Patch(facecolor=C.COLOR_EO, alpha=0.5, edgecolor=C.COLOR_EO, label="HYPER-P (H)"),
           Patch(facecolor=C.COLOR_CONV, alpha=0.5, edgecolor=C.COLOR_CONV, label="EMO-1/CHIRPS (E)"),
           Patch(facecolor="white", edgecolor=C.MUTED, hatch="//////", label="Default (uncalibrated)")]
fig.legend(handles=handles, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.025, 1, 1))
C.save_figure(fig, "fig03_kge_boxplots")
