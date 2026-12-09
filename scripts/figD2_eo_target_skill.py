"""Fig. D2: agreement of simulated soil moisture and evapotranspiration with the EO
calibration targets for every experiment (named by its targets, coloured by forcing) and basin (eo_target_skill.py):
(a, b) median monthly SPAEF of SM (2016-01 to 2022-09) and ET (2007-01 to
2021-12); (c, d) median over cells of the temporal correlation of the monthly
anomalies (seasonal cycle removed).

Inputs:  data/basins/eo_target_skill_1km.csv
Outputs: output/figures/figD2_eo_target_skill.png / .pdf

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
PANELS = [("spaef_median", "sm", "SPAEF, soil moisture", np.arange(-0.3, 0.61, 0.1)),
          ("spaef_median", "et", "SPAEF, evapotranspiration", np.arange(-0.3, 0.61, 0.1)),
          ("r_anom_cell_median", "sm", "Anomaly $r$, soil moisture", np.arange(0.1, 0.81, 0.1)),
          ("r_anom_cell_median", "et", "Anomaly $r$, evapotranspiration", np.arange(0.1, 0.81, 0.1))]

C.apply_house_style()
d = C.load_proc("eo_target_skill_1km.csv").set_index(["experiment", "basin", "variable"])
fig, axes = plt.subplots(1, 4, figsize=(C.WIDTH, 5.6), sharey=True)
for k, (ax, (col, var, title, lev)) in enumerate(zip(axes, PANELS)):
    m = np.array([[d.loc[(e, b, var), col] for b in C.BASINS] for e in ORDER])
    cmap = C.discrete_cmap("YlGnBu", len(lev) - 1, 0.05, 0.9)
    norm = BoundaryNorm(lev, cmap.N)
    im = ax.imshow(np.clip(m, lev[0] + 1e-6, lev[-1] - 1e-6), cmap=cmap, norm=norm, aspect="auto")
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            f = norm(np.clip(m[i, j], lev[0], lev[-1] - 1e-6)) / (cmap.N - 1)
            ax.text(j, i, f"{m[i, j]:.2f}".replace("-", "−"), ha="center", va="center", fontsize=5.2,
                    color="white" if f > 0.65 else C.INK)
    for y in (3.5, 9.5, 15.5, 21.5):
        ax.axhline(y, color="white", lw=1.6)
    ax.set_xticks(range(3))
    ax.set_xticklabels([C.BASIN_LABEL[b] for b in C.BASINS])
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    C.panel_title(ax, "abcd"[k], title, fontsize=C.FONT_SMALL + 0.3)
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.04, fraction=0.035, ticks=lev[::2])
    C.style_colorbar(cb)
C.row_groups(axes[0], ORDER)
axes[0].text(-0.06, 1.012, "EMO-1/CHIRPS (E)", color=C.COLOR_CONV, fontsize=C.FONT_SMALL, ha="right",
             va="bottom", transform=axes[0].transAxes)
axes[0].text(-0.06, 1.036, "HYPER-P (H)", color=C.COLOR_EO, fontsize=C.FONT_SMALL, ha="right", va="bottom",
             transform=axes[0].transAxes)
C.save_figure(fig, "figD2_eo_target_skill")
