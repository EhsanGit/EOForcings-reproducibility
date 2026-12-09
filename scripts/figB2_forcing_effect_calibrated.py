"""Fig. B2: forcing effect within each objective family: paired dKGE of the run
with HYPER-P against the run with EMO-1/CHIRPS for the same objective and targets
(x1 - x5, x2 - x6, x4 - x8; e.g. SPAEF-SM), next to the reference contrasts
(Default: exp30 - exp10, Q-cal: qcalH - qcalE). Numbers: share of gauges where
the HYPER-P run is better (%); filled marker: Benjamini-Hochberg adjusted
Wilcoxon p < 0.05.

Inputs:  data/basins/kge_gauges_window_1km.csv, delta_kge_significance_1km.csv
Outputs: output/figures/figB2_forcing_effect_calibrated.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt

from eofo import common as C

YLIM = (-0.8, 0.8)
PAIRS = [("exp30", "exp10", "Default"), ("qcalH", "qcalE", "Q-cal")]
for title, dec, obj, withq in C.FAMILIES:
    for a, b in zip(C.TARGET_DIGITS["EO"], C.TARGET_DIGITS["EMO/CHIRPS"]):
        PAIRS.append((f"exp{dec}{a}", f"exp{dec}{b}", C.run_name(f"exp{dec}{a}")))

C.apply_house_style()
g = C.load_gauges()
fig, axes = plt.subplots(3, 1, figsize=(C.WIDTH, 6.2), sharex=True)
for i, (ax, basin) in enumerate(zip(axes, C.BASINS)):
    for x, (a, b, lab) in enumerate(PAIRS):
        d = C.paired(g, a, b, basin)
        s = C.stats_bh(g, a, b, basin)
        v, _ = C.clip_low(d.d, YLIM[0])
        col = C.COLOR_REF if x < 2 else C.COLOR_EO
        C.boxplot(ax, v, x, col)
        tr = ax.get_xaxis_transform()
        ax.plot(x, 1.13, "o", ms=3.4, mec=col, mfc=col if s["p_bh"] < 0.05 else "white", mew=0.8,
                transform=tr, clip_on=False)
        ax.text(x, 1.045, f"{100 * s['win']:.0f}", ha="center", va="center", fontsize=5.6, color=C.INK2,
                transform=tr)
    C.column_groups(ax, [a for a, _, _ in PAIRS], y=1.24, titles=(i == 0))
    ax.axhspan(-C.TOLERANCE, C.TOLERANCE, color=C.COLOR_SAME, alpha=0.35, lw=0, zorder=0)
    ax.axhline(0, color=C.INK, lw=0.6)
    ax.set_ylim(*YLIM)
    ax.set_ylabel("ΔKGE (H − E)")
    C.hgrid(ax)
    C.panel_title(ax, "abc"[i], C.BASIN_LABEL[basin], pad=20 if i else 34)
axes[-1].set_xticks(range(len(PAIRS)))
axes[-1].set_xticklabels([C.short_label(a) for a, b, lab in PAIRS])
fig.tight_layout(h_pad=1.5)
C.save_figure(fig, "figB2_forcing_effect_calibrated")
