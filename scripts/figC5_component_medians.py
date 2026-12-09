"""Fig. S2 of the Supplement: median daily KGE, r, alpha and beta (2007-2022, about 1 km) of every
experiment (named by its targets, coloured by forcing) and basin on the gauges evaluated by all experiments, on discrete
colour scales (sequential for KGE and r, diverging around 1 for alpha and beta).

Inputs:  data/basins/kge_gauges_window_1km.csv
Outputs: output/figures/figC5_component_medians.png / .pdf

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

ORDER = C.REFERENCES + C.calibrated()
COMP = [("kge", "KGE", np.arange(-0.4, 0.81, 0.1), "YlGnBu"),
        ("kge_r", "$r$", np.arange(0.3, 0.91, 0.05), "YlGnBu"),
        ("kge_alpha", "$\\alpha$", np.array([0.2, 0.4, 0.6, 0.8, 0.9, 1.1, 1.2, 1.4, 1.6, 1.8]), "PuOr"),
        ("kge_beta", "$\\beta$", np.array([0.2, 0.4, 0.6, 0.8, 0.9, 1.1, 1.2, 1.4, 1.6, 1.8]), "PuOr")]

C.apply_house_style()
g = C.load_gauges()
med = {}
for basin in C.BASINS:
    st = C.common_stations(g, ORDER, basin)
    med[basin] = g[(g.basin == basin) & g.station.isin(st)].groupby("experiment")[[c for c, *_ in COMP]].median()
fig, axes = plt.subplots(1, 4, figsize=(C.WIDTH, 5.6), sharey=True)
for k, (ax, (c, title, lev, cm)) in enumerate(zip(axes, COMP)):
    m = np.array([[med[b].loc[e, c] for b in C.BASINS] for e in ORDER])
    cmap = C.discrete_cmap(cm, len(lev) - 1, 0.1, 0.9)
    norm = BoundaryNorm(lev, cmap.N)
    im = ax.imshow(np.clip(m, lev[0] + 1e-6, lev[-1] - 1e-6), cmap=cmap, norm=norm, aspect="auto")
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            f = norm(np.clip(m[i, j], lev[0], lev[-1] - 1e-6)) / (cmap.N - 1)
            dark = f > 0.7 if cm == "YlGnBu" else abs(f - 0.5) > 0.35
            ax.text(j, i, f"{m[i, j]:.2f}".replace("-", "−"), ha="center", va="center", fontsize=5.2,
                    color="white" if dark else C.INK)
    for y in (3.5, 9.5, 15.5, 21.5):
        ax.axhline(y, color="white", lw=1.6)
    ax.set_xticks(range(3))
    ax.set_xticklabels([C.BASIN_LABEL[b] for b in C.BASINS])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    C.panel_title(ax, "abcd"[k], title)
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.04, fraction=0.035,
                      ticks=lev[::4] if c == "kge" else lev[::2])
    C.style_colorbar(cb)
C.row_groups(axes[0], ORDER)
axes[0].text(-0.06, 1.012, "EMO-1/CHIRPS (E)", color=C.COLOR_CONV, fontsize=C.FONT_SMALL, ha="right",
             va="bottom", transform=axes[0].transAxes)
axes[0].text(-0.06, 1.036, "HYPER-P (H)", color=C.COLOR_EO, fontsize=C.FONT_SMALL, ha="right", va="bottom",
             transform=axes[0].transAxes)
C.save_figure(fig, "figC5_component_medians")
