"""Fig. E2: median daily KGE per season (DJF, MAM, JJA, SON) of every experiment
and basin (2007-2022, about 1 km), on the gauges evaluated by all experiments,
on a discrete diverging scale: warm below 0, blue above; -0.41 marks the mean-flow benchmark (Knoben et al., 2019).

Inputs:  data/basins/flow_regime_gauges_1km.csv
Outputs: output/figures/figE2_seasonal_kge_all.png / .pdf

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
SEAS = ["djf", "mam", "jja", "son"]
# KGE classes: below -0.41 worse than the mean-flow benchmark (Knoben et al., 2019),
# warm colours below 0, blues for positive skill
LEV = np.array([-1.0, -0.41, -0.2, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])

C.apply_house_style()
f = C.load_proc("flow_regime_gauges_1km.csv")
fig, axes = plt.subplots(1, 3, figsize=(C.WIDTH, 5.6), sharey=True)
from matplotlib.colors import ListedColormap
_rdylbu = plt.get_cmap("RdYlBu")
cmap = ListedColormap(list(_rdylbu(np.linspace(0.02, 0.38, 3))) + list(_rdylbu(np.linspace(0.58, 1.0, 7))))
cmap.set_under(_rdylbu(0.0))
norm = BoundaryNorm(LEV, cmap.N)
for j, (ax, basin) in enumerate(zip(axes, C.BASINS)):
    st = C.common_stations(f, ORDER, basin)
    b = f[(f.basin == basin) & f.station.isin(st)].groupby("experiment")[[f"kge_{s}" for s in SEAS]].median()
    m = np.array([[b.loc[e, f"kge_{s}"] for s in SEAS] for e in ORDER])
    im = ax.imshow(np.clip(m, LEV[0] + 1e-6, LEV[-1] - 1e-6), cmap=cmap, norm=norm, aspect="auto")
    for i in range(m.shape[0]):
        for k in range(m.shape[1]):
            fr = norm(np.clip(m[i, k], LEV[0], LEV[-1] - 1e-6)) / (cmap.N - 1)
            ax.text(k, i, f"{m[i, k]:.2f}".replace("-", "−"), ha="center", va="center", fontsize=5.2,
                    color="white" if (fr > 0.75 or fr < 0.12) else C.INK)
    for y in (3.5, 9.5, 15.5, 21.5):
        ax.axhline(y, color="white", lw=1.6)
    ax.set_xticks(range(4))
    ax.set_xticklabels([C.SEASON_LABEL[s] for s in SEAS])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    C.panel_title(ax, "abc"[j], C.BASIN_LABEL[basin])
C.row_groups(axes[0], ORDER)
axes[0].text(-0.06, 1.012, "EMO-1/CHIRPS (E)", color=C.COLOR_CONV, fontsize=C.FONT_SMALL, ha="right",
             va="bottom", transform=axes[0].transAxes)
axes[0].text(-0.06, 1.036, "HYPER-P (H)", color=C.COLOR_EO, fontsize=C.FONT_SMALL, ha="right", va="bottom",
             transform=axes[0].transAxes)
fig.tight_layout(rect=(0, 0.06, 1, 1))
cax = fig.add_axes([0.3, 0.03, 0.5, 0.013])
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=LEV, extend="min")
cb.ax.set_xticklabels([f"{v:g}".replace("-", "−") for v in LEV])
C.style_colorbar(cb, "Median daily KGE")
C.save_figure(fig, "figE2_seasonal_kge_all")
