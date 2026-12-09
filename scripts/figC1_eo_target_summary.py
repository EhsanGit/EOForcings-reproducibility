"""Fig. C1: summary of the EO-target calibrations, daily discharge 2007-2022 at about 1 km.
  (a) median change in daily KGE of every EO-target run against the reference with the
      same forcing (without Q: Default; with Q: Q-cal), with the interquartile range
      of the gauges; marker = basin, colour = forcing; grey band +-0.10
  (b) flow duration curve signatures (Yilmaz et al., 2008) of the Default runs and the
      runs without Q on soil moisture or evapotranspiration with both objectives
      (SPAEF-SM, SPAEF-ET, PD-SM, PD-ET), values above 400 % drawn at the edge with their value: median bias of the high-flow volume (FHV, top 2 %), of the slope of
      the mid-segment (FMS, 20-70 %), of the low-flow volume (BLV, bottom 30 %, linear,
      low_flow_bias.py) and of the Richards-Baker flashiness index (RB, simulated /
      observed - 1); gauges evaluated by all runs shown
  (c) KGE component that dominates the change at most gauges, over the 72 contrasts
      of the EO-target runs against their references (kge_component_change.py)

Inputs:  data/basins/kge_gauges_window_1km.csv;
         data/basins/flow_regime_gauges_1km.csv, low_flow_gauges_1km.csv,
         kge_component_change_1km.csv
Outputs: output/figures/figC1_eo_target_summary.png / .pdf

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
BASIN_SHADE = {"po": "#3d3d3d", "rhine": "#8c8c8c", "tugela": "#cfcfcf"}
YLIM = (-0.75, 0.3)
SIGS = [("fhv", "FHV"), ("fms", "FMS"), ("blv", "BLV"), ("rb", "RB")]
SIG_RUNS = [("Default", {"EO": "exp30", "EMO/CHIRPS": "exp10"}),
            ("SPAEF-SM", {"EO": "exp31", "EMO/CHIRPS": "exp35"}),
            ("SPAEF-ET", {"EO": "exp32", "EMO/CHIRPS": "exp36"}),
            ("PD-SM", {"EO": "exp51", "EMO/CHIRPS": "exp55"}),
            ("PD-ET", {"EO": "exp52", "EMO/CHIRPS": "exp56"})]
SIG_LIM = (-100, 400)

C.apply_house_style()
g = C.load_gauges()
f = C.load_proc("flow_regime_gauges_1km.csv").merge(C.load_proc("low_flow_gauges_1km.csv"),
                                                    on=["experiment", "basin", "station"], how="left")
f["rb"] = 100 * (f.rb_sim / f.rb_obs - 1)
comp = C.load_proc("kge_component_change_1km.csv")
comp = comp[comp.family == "reference"]

fig = plt.figure(figsize=(C.WIDTH, 5.2))
gs = fig.add_gridspec(2, 5, height_ratios=[1.25, 1], width_ratios=[1, 1, 1, 1, 1.25], hspace=0.5, wspace=0.42)

# (a) every EO-target run against its reference
ax = fig.add_subplot(gs[0, :])
names, x = [], 0
off_f = {"EO": -0.17, "EMO/CHIRPS": 0.17}  # (b) uses the same offsets
off_b = {"po": -0.07, "rhine": 0.0, "tugela": 0.07}
for gi, (with_q, title) in enumerate(((False, "without Q"), (True, "with Q"))):
    start = x
    for _, dec, obj, q in C.FAMILIES:
        if q != with_q:
            continue
        for dig in (1, 2, 4):
            for forcing in ("EO", "EMO/CHIRPS"):
                e = f"exp{dec}{dig + (0 if forcing == 'EO' else 4)}"
                col = C.FORCING_COLOR[forcing]
                for basin in C.BASINS:
                    d = C.paired(g, e, C.reference_of(e), basin).d
                    q1, med, q3 = np.percentile(d, [25, 50, 75])
                    xx = x + off_f[forcing] + off_b[basin]
                    ax.plot([xx, xx], np.clip([q1, q3], *YLIM), color=col, lw=0.6, alpha=0.7)
                    ax.plot(xx, np.clip(med, *YLIM), MARK[basin], ms=3.4, color=col, mec=col, mew=0.6, zorder=4)
            names.append((x, C.run_name(e)))
            x += 1
    ax.text((start + x - 1) / 2, YLIM[1] - 0.02, title, ha="center", va="top", fontsize=C.FONT, color=C.INK2)
    if gi == 0:
        ax.axvline(x - 0.5, color=C.MUTED, lw=0.5)
ax.axhspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0, zorder=0)
ax.axhline(0, color=C.INK, lw=0.6)
ax.set_xlim(-0.6, x - 0.4)
ax.set_ylim(*YLIM)
ax.set_xticks([p for p, _ in names])
ax.set_xticklabels([n for _, n in names], rotation=25, ha="right", rotation_mode="anchor")
ax.set_ylabel("ΔKGE against the reference\n(median and IQR of the gauges)")
C.hgrid(ax)
C.panel_title(ax, "a", "Discharge skill of the EO-target calibrations")

# (b) flow duration curve signatures
axes_b = [fig.add_subplot(gs[1, k]) for k in range(4)]
for k, (sig, label) in enumerate(SIGS):
    ax = axes_b[k]
    for i, (name, runs) in enumerate(SIG_RUNS):
        for forcing, e in runs.items():
            col = C.FORCING_COLOR[forcing]
            for basin in C.BASINS:
                st = C.common_stations(f, [r for _, rr in SIG_RUNS for r in rr.values()], basin)
                v = f[(f.experiment == e) & (f.basin == basin) & f.station.isin(st)][sig].median()
                xx = i + off_f[forcing] + off_b[basin]
                ax.plot(xx, np.clip(v, *SIG_LIM), MARK[basin], ms=3.2, clip_on=False,
                        color=col, mfc=col if name != "Default" else "white", mew=0.7)
                if v > SIG_LIM[1]:
                    ax.annotate(f"{v:.0f}", (xx, SIG_LIM[1]), xytext=(-3 if forcing == "EO" else 3, -3), textcoords="offset points",
                                ha="right" if forcing == "EO" else "left", va="top", fontsize=5.0, color=col)
    ax.axhline(0, color=C.INK, lw=0.6)
    ax.set_xticks(range(len(SIG_RUNS)))
    ax.set_xticklabels([n for n, _ in SIG_RUNS], rotation=45, ha="right", rotation_mode="anchor", fontsize=C.FONT_SMALL)
    ax.set_xlim(-0.5, len(SIG_RUNS) - 0.5)
    ax.set_ylim(*SIG_LIM)
    ax.spines["top"].set_visible(False)
    if k == 0:
        ax.set_ylabel("Median bias (%)")
    else:
        ax.set_yticklabels([])
    C.hgrid(ax)
    if k == 0:
        C.panel_title(ax, "b", label)
    else:
        ax.set_title(label, loc="left")

# (c) dominant KGE component
ax = fig.add_subplot(gs[1, 4])
comps = [("r", "$r$"), ("alpha", r"$\alpha$"), ("beta", r"$\beta$")]
bottom = np.zeros(len(comps))
for basin in C.BASINS:
    n = np.array([(comp[comp.basin == basin].dominant == c).sum() for c, _ in comps])
    ax.bar(range(len(comps)), n, 0.6, bottom=bottom, color=BASIN_SHADE[basin], edgecolor="white", lw=0.4)
    bottom += n
for i, v in enumerate(bottom):
    ax.text(i, v + 1.2, f"{v:.0f}", ha="center", va="bottom", fontsize=C.FONT_SMALL)
ax.set_xticks(range(len(comps)))
ax.set_xticklabels([t for _, t in comps])
ax.set_ylim(0, 72)
ax.set_ylabel(f"Contrasts (of {len(comp)})")
ax.legend(handles=[Patch(facecolor=BASIN_SHADE[b], label=C.BASIN_LABEL[b]) for b in C.BASINS],
          loc="upper left", fontsize=5.6, handlelength=1.0)
C.hgrid(ax)
C.panel_title(ax, "c", "Dominant KGE term")

handles = [Patch(facecolor=C.COLOR_EO, label="HYPER-P (H)"), Patch(facecolor=C.COLOR_CONV, label="EMO-1/CHIRPS (E)")]
handles += [Line2D([], [], ls="", marker=MARK[b], color=C.INK2, ms=3.6, label=C.BASIN_LABEL[b]) for b in C.BASINS]
handles += [Patch(facecolor=C.COLOR_SAME, alpha=0.6, label="±0.10")]
fig.legend(handles=handles, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.01), columnspacing=1.0)
fig.subplots_adjust(left=0.08, right=0.99, top=0.95, bottom=0.13)
C.save_figure(fig, "figC1_eo_target_summary")
