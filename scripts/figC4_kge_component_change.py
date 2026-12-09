"""Fig. C3: attribution of the discharge-skill changes to the KGE components. For
the forcing contrasts of the references (Default and Q-cal, HYPER-P - EMO-1/CHIRPS;
exp30 - exp10, qcalH - qcalE) and for
every EO-target experiment against its reference, the median paired change of
KGE, correlation r and the closeness-to-one scores alpha* and beta*
(exp(-|ln x|), as in WRR2) per basin, on a discrete diverging scale (blue =
better). A dot marks the component that dominates the change of the KGE distance
at most gauges (kge_component_change.py).

Inputs:  data/basins/kge_component_change_1km.csv
Outputs: output/figures/figC4_kge_component_change.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm

from eofo import common as C

COLS = [("median_dkge", "KGE", None), ("median_dr", "$r$", "r"),
        ("median_dalpha_star", "α*", "alpha"), ("median_dbeta_star", "β*", "beta")]
LEVELS = np.round(np.arange(-0.30, 0.301, 0.05), 2)

C.apply_house_style()
c = C.load_proc("kge_component_change_1km.csv")
rows = [("exp30", "exp10"), ("qcalH", "qcalE")] + [(e, C.reference_of(e)) for e in C.calibrated()]
cmap = C.discrete_cmap("RdBu", len(LEVELS) - 1, 0.08, 0.92)
norm = BoundaryNorm(LEVELS, cmap.N)

fig, axes = plt.subplots(1, 3, figsize=(C.WIDTH, 5.4), sharey=True)
for j, (ax, basin) in enumerate(zip(axes, C.BASINS)):
    sub = c[c.basin == basin].set_index(["experiment", "reference"])
    M = np.array([[sub.loc[r, k] for k, _, _ in COLS] for r in rows], float)
    ax.imshow(np.clip(M, LEVELS[0] + 1e-6, LEVELS[-1] - 1e-6), cmap=cmap, norm=norm, aspect="auto")
    for i, r in enumerate(rows):
        for k, (key, _, comp) in enumerate(COLS):
            v = M[i, k]
            ax.text(k, i, ("0.00" if abs(v) < 0.005 else f"{v:+.2f}".replace("-", "−")), ha="center", va="center", fontsize=5.2,
                    color="white" if abs(v) > 0.17 else C.INK)
            if comp and sub.loc[r, "dominant"] == comp:
                ax.plot(k + 0.36, i - 0.28, "o", ms=1.8, color=C.INK, mec="white", mew=0.3)
    for y in (1.5,) + tuple(1.5 + 6 * n for n in (1, 2, 3)):
        ax.axhline(y, color="white", lw=1.6)
    ax.axvline(0.5, color="white", lw=1.6)
    ax.set_xticks(range(len(COLS)))
    ax.set_xticklabels([t for _, t, _ in COLS])
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    C.panel_title(ax, "abc"[j], C.BASIN_LABEL[basin], pad=14)
C.row_groups(axes[0], [a for a, _ in rows])
for k in (0, 1):     # forcing contrasts of the references
    axes[0].get_yticklabels()[k].set_text(f"{C.run_name(rows[k][0])} (H − E)")
    axes[0].get_yticklabels()[k].set_color(C.INK)
axes[0].set_yticklabels([t.get_text() for t in axes[0].get_yticklabels()])
for k, (a, _) in enumerate(rows):
    axes[0].get_yticklabels()[k].set_color(C.INK if k < 2 else C.FORCING_COLOR[C.DESIGN[a][1]])
fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=0.6)
cax = fig.add_axes([0.3, 0.035, 0.5, 0.015])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal",
                  ticks=LEVELS[::2], extend="both")
C.style_colorbar(cb, "Median paired change (experiment − reference); blue: closer to the ideal value")
fig.text(0.01, 0.045, "HYPER-P (H)", color=C.COLOR_EO, fontsize=C.FONT_SMALL, ha="left")
fig.text(0.01, 0.025, "EMO-1/CHIRPS (E)", color=C.COLOR_CONV, fontsize=C.FONT_SMALL, ha="left")
C.save_figure(fig, "figC4_kge_component_change")
