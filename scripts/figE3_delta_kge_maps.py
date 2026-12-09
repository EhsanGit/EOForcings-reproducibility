"""Fig. E3: where the key contrasts gain or lose discharge skill. Gauge-wise dKGE
(daily, 2007-2022, about 1 km) on maps of the three basins (equal map boxes),
one row per contrast:
  Default: H - E                exp30 - exp10
  Q-cal: H - E                 qcalH - qcalE
  SPAEF-SM (H) - Default        exp31 - exp30
  PD-SM+ET+Q (E) - Q-cal       exp68 - qcalE
(H: HYPER-P; E: EMO-1 in the Po and Rhine, CHIRPS in the Tugela)
Background: semi-transparent grey hillshade inside the basin, basin outline,
main river and main tributaries. Discrete diverging scale (blue: better, grey:
within +-0.05). Gauges are drawn from large to small mean flow, so headwater
gauges stay visible. Corners: number of gauges (upper left); median dKGE and the
shares of gauges better and worse by more than 0.10 (upper right). Basin names
above the columns.

Inputs:  data/basins/kge_gauges_window_1km.csv
         data/basins/gauge_coordinates.csv, basin_masks_1km.npz
         data/gis/ (DEM and rivers, see eofo/maps.py)
Outputs: output/figures/figE3_delta_kge_maps.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (maps redrawn with cartopy 2026-10-27)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap

from eofo import common as C
from eofo import maps as M

ROWS = [("exp30", "exp10", "Default: H − E"),
        ("qcalH", "qcalE", "Q-cal: H − E"),
        ("exp31", "exp30", "SPAEF-SM (H) − Default"),
        ("exp68", "qcalE", "PD-SM+ET+Q (E) − Q-cal")]
LEVELS = [-0.5, -0.3, -0.2, -0.1, -0.05, 0.05, 0.1, 0.2, 0.3, 0.5]

# rigid layout (inches), the same map box as figA1
LEFT, GAP, RIGHT = 0.36, 0.30, 0.66
BOX_W = (C.WIDTH - LEFT - RIGHT - 2 * GAP) / 3
BOX_H = BOX_W / M.BOX_ASPECT
TOP, VGAP, BOTTOM = 0.20, 0.36, 0.55
HEIGHT = TOP + 4 * BOX_H + 3 * VGAP + BOTTOM


def box(row, col):
    y_top = HEIGHT - TOP - row * (BOX_H + VGAP)
    return [(LEFT + col * (BOX_W + GAP)) / C.WIDTH, (y_top - BOX_H) / HEIGHT, BOX_W / C.WIDTH, BOX_H / HEIGHT]


C.apply_house_style()
g = C.load_gauges()
xy = C.load_proc("gauge_coordinates.csv").set_index(["basin", "station"])
cols = plt.get_cmap("RdBu")(np.linspace(0.05, 0.95, len(LEVELS) + 1))
cmap = ListedColormap(list(cols[1:5]) + [C.COLOR_SAME] + list(cols[6:-1]))
cmap.set_under(cols[0])
cmap.set_over(cols[-1])
norm = BoundaryNorm(LEVELS, cmap.N)

fig = plt.figure(figsize=(C.WIDTH, HEIGHT))
basins = {}
for basin in C.BASINS:
    extent = M.fit_extent(M.basin_bounds(basin), M.BOX_ASPECT)
    d = M.load_basin(basin, extent)
    basins[basin] = (extent, d, M.grey_hillshade_rgba(d["dem"], alpha=0.45))

k = 0
for i, (a, b_, title) in enumerate(ROWS):
    for j, basin in enumerate(C.BASINS):
        extent, d, shade = basins[basin]
        ax = fig.add_axes(box(i, j), projection=M.PC)
        M.basemap(ax, extent)
        ax.imshow(shade, origin="upper", extent=M.dem_extent(d), transform=M.PC, interpolation="bilinear",
                  zorder=2)
        M.draw_rivers(ax, d, main_lw=0.7, trib_lw=0.35, alpha=0.55)
        M.draw_outline(ax, d, lw=0.6)
        dd = C.paired(g, a, b_, basin)
        s = C.stats(dd.d)
        p = xy.loc[[(basin, st) for st in dd.index]].assign(d=dd.d.values)
        p = p.sort_values("average", ascending=False, na_position="first")
        ax.scatter(p.lon, p.lat, c=p.d, cmap=cmap, norm=norm, s=7 if basin != "tugela" else 16,
                   lw=0.25, ec=C.INK, transform=M.PC, zorder=8)
        if i == 0:
            M.scale_bar(ax, extent, km=M.SCALE_KM[basin])
        M.style_frame(ax)
        M.inner_ticks(ax, extent, labels=True)
        ax.text(0.97, 0.96,
                f"median {s['median']:+.2f}\nbetter {100 * s['better']:.0f} %\nworse {100 * s['worse']:.0f} %"
                .replace("-", "−"), transform=ax.transAxes, ha="right", va="top", fontsize=5.2, zorder=1.5,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
        C.panel_title(ax, "abcdefghijkl"[k], C.BASIN_LABEL[basin] if i == 0 else "", fontsize=C.FONT)
        k += 1
    p = ax.get_position()
    fig.text(p.x1 + 0.012, p.y0 + p.height / 2, title.replace(" − ", "\n− ") if len(title) > 16 else title, rotation=270, va="center",
             ha="left", fontsize=C.FONT, linespacing=1.3)

p0, p1 = fig.axes[-3].get_position(), fig.axes[-1].get_position()
cax = fig.add_axes([p0.x0, (BOTTOM - 0.32) / HEIGHT, p1.x1 - p0.x0, 0.09 / HEIGHT])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal",
                  ticks=LEVELS, extend="both", extendfrac=0.025)
C.style_colorbar(cb, "ΔKGE (blue: better, red: worse)")
cb.ax.set_xticklabels([f"{v:+.2f}".replace("-", "−").replace("+0.00", "0") for v in LEVELS])
C.save_figure(fig, "figE3_delta_kge_maps")
