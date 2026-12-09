"""Fig. B3: forcing effect on the volumetric error of daily discharge, as Fig. B2 for the
KGE. Gauge-wise change of the volumetric error |PBIAS| = 100 |beta - 1| between the run
with EMO-1/CHIRPS and the run with HYPER-P for the same objective and targets
(positive: the HYPER-P run is closer to the observed volume), next to the reference
pairs (Default, Q-cal). Numbers: share of gauges where the HYPER-P run has the smaller
volumetric error (%); filled marker: two-sided Wilcoxon signed-rank test,
Benjamini-Hochberg adjusted over the 42 pairs of this figure, p < 0.05.

Inputs:  data/basins/kge_gauges_window_1km.csv
Outputs: output/figures/figB3_volumetric_error.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-11-05
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import false_discovery_control, wilcoxon

from eofo import common as C

YLIM = (-60, 60)
PAIRS = [("exp30", "exp10"), ("qcalH", "qcalE")]
for title, dec, obj, withq in C.FAMILIES:
    for a, b in zip(C.TARGET_DIGITS["EO"], C.TARGET_DIGITS["EMO/CHIRPS"]):
        PAIRS.append((f"exp{dec}{a}", f"exp{dec}{b}"))

C.apply_house_style()
g = C.load_gauges().copy()
g["abs_pbias"] = 100 * (g.kge_beta - 1).abs()
res = {}
for basin in C.BASINS:
    for a, b in PAIRS:
        d = -C.paired(g, a, b, basin, col="abs_pbias").d        # |PBIAS(E)| - |PBIAS(H)|
        res[(a, basin)] = (d, wilcoxon(d).pvalue)
p_bh = dict(zip(res, false_discovery_control([p for _, p in res.values()], method="bh")))

fig, axes = plt.subplots(3, 1, figsize=(C.WIDTH, 6.2), sharex=True)
for i, (ax, basin) in enumerate(zip(axes, C.BASINS)):
    for x, (a, b) in enumerate(PAIRS):
        d = res[(a, basin)][0]
        col = C.COLOR_REF if x < 2 else C.COLOR_EO
        C.boxplot(ax, np.clip(d.values, *YLIM), x, col)
        tr = ax.get_xaxis_transform()
        ax.plot(x, 1.13, "o", ms=3.4, mec=col, mfc=col if p_bh[(a, basin)] < 0.05 else "white", mew=0.8,
                transform=tr, clip_on=False)
        ax.text(x, 1.045, f"{100 * (d > 0).mean():.0f}", ha="center", va="center", fontsize=5.6,
                color=C.INK2, transform=tr)
    C.column_groups(ax, [a for a, _ in PAIRS], y=1.24, titles=(i == 0))
    ax.axhspan(-10, 10, color=C.COLOR_SAME, alpha=0.35, lw=0, zorder=0)
    ax.axhline(0, color=C.INK, lw=0.6)
    ax.set_ylim(*YLIM)
    ax.set_ylabel("|PBIAS(E)| − |PBIAS(H)| (pp)")
    C.hgrid(ax)
    C.panel_title(ax, "abc"[i], C.BASIN_LABEL[basin], pad=20 if i else 34)
axes[-1].set_xticks(range(len(PAIRS)))
axes[-1].set_xticklabels([C.short_label(a) for a, _ in PAIRS])
fig.tight_layout(h_pad=1.5)
C.save_figure(fig, "figB3_volumetric_error")
for basin in C.BASINS:
    w = [100 * (res[(a, basin)][0] > 0).mean() for a, _ in PAIRS]
    s = [p_bh[(a, basin)] < 0.05 for a, _ in PAIRS]
    print(basin, "H closer (%):", np.round(w).astype(int).tolist(), "significant:", sum(s), "of", len(s),
          "| among significant, H closer:", sum(1 for k, a in enumerate(PAIRS) if s[k] and w[k] > 50))
