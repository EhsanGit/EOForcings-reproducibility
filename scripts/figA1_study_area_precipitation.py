"""Fig. A1: study basins and the two precipitation forcings, 2007-2022, as read by
mHM on the 1 km grid; one column per basin (Po, Rhine, Tugela), map boxes of
equal size:
  (a-c) elevation with hillshade, main river and main tributaries, and the
        discharge gauges evaluated in this study
  (d-f) mean annual precipitation of HYPER-P
  (g-i) difference HYPER-P - EMO-1 (Po, Rhine) / CHIRPS (Tugela); basin means
        of both forcings and their difference in the corner
  (j-l) mean monthly basin-mean precipitation of both forcings
Discrete colour scales; each colour bar is as tall as the map boxes of its row.

Inputs:  data/basins/precip_mean_annual_1km.npz, precip_basin_monthly.csv,
         precip_basin_annual.csv, basin_masks_1km.npz, gauge_coordinates.csv
         data/basins/kge_gauges_window_1km.csv (gauges evaluated)
         data/gis/ (DEM and rivers, see eofo/maps.py)
Outputs: output/figures/figA1_study_area_precipitation.png / .pdf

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
from eofo.paths import data_file

P_LEV = [600, 800, 1000, 1200, 1400, 1600, 1800, 2000, 2500, 3000]
D_LEV = [-600, -400, -200, -100, -50, 50, 100, 200, 400, 600]

# rigid layout (inches): three equal map boxes per row, colour bar on the right
LEFT, GAP, RIGHT = 0.50, 0.30, 0.66
BOX_W = (C.WIDTH - LEFT - RIGHT - 2 * GAP) / 3
BOX_H = BOX_W / M.BOX_ASPECT
TOP, VGAP, LINE_H, BOTTOM = 0.20, 0.34, 0.95, 0.28
HEIGHT = TOP + 3 * (BOX_H + VGAP) + LINE_H + BOTTOM


def extended_cmap(name, levels, lo=0.05, hi=0.95):
    """Discrete colours for len(levels)-1 classes plus under/over colours."""
    cols = plt.get_cmap(name)(np.linspace(lo, hi, len(levels) + 1))
    cmap = ListedColormap(cols[1:-1])
    cmap.set_under(cols[0])
    cmap.set_over(cols[-1])
    return cmap, BoundaryNorm(levels, cmap.N)


def box(row, col, h=BOX_H):
    y_top = HEIGHT - TOP - row * (BOX_H + VGAP)
    return [(LEFT + col * (BOX_W + GAP)) / C.WIDTH, (y_top - h) / HEIGHT, BOX_W / C.WIDTH, h / HEIGHT]


C.apply_house_style()
maps = np.load(data_file("basins", "precip_mean_annual_1km.npz"))
geo = np.load(data_file("basins", "basin_masks_1km.npz"))
mon = C.load_proc("precip_basin_monthly.csv")
ann = C.load_proc("precip_basin_annual.csv").groupby(["basin", "forcing"]).p_mm.mean()
xy = C.load_proc("gauge_coordinates.csv")
g = C.load_gauges()
pc, pn = extended_cmap("YlGnBu", P_LEV, 0.08, 0.98)
dc, dn = extended_cmap("BrBG", D_LEV, 0.02, 0.98)

fig = plt.figure(figsize=(C.WIDTH, HEIGHT))
row_axes = {0: [], 1: [], 2: []}
for j, basin in enumerate(C.BASINS):
    extent = M.fit_extent(M.basin_bounds(basin), M.BOX_ASPECT)
    d = M.load_basin(basin, extent)
    lat, lon, m = geo[f"{basin}_lat"], geo[f"{basin}_lon"], geo[f"{basin}_mask"]
    eo = np.where(m > 0, maps[f"{basin}_eo"], np.nan)
    conv = np.where(m > 0, maps[f"{basin}_conv"], np.nan)
    conv_name = C.forcing_name("EMO/CHIRPS", basin)
    st = set(g[(g.basin == basin) & (g.experiment == "exp30")].station)
    p = xy[(xy.basin == basin) & xy.station.isin(st)]

    # (a-c) elevation, rivers and gauges
    ax = fig.add_axes(box(0, j), projection=M.PC)
    M.basemap(ax, extent)
    ax.imshow(M.hillshade_rgba(d["dem"]), origin="upper", extent=M.dem_extent(d), transform=M.PC,
              interpolation="bilinear", zorder=2)
    M.draw_rivers(ax, d)
    M.draw_outline(ax, d)
    ax.scatter(p.lon, p.lat, s=1.6 if basin != "tugela" else 4, c="black", lw=0, transform=M.PC, zorder=8)
    M.scale_bar(ax, extent, km=M.SCALE_KM[basin])
    M.style_frame(ax)
    M.inner_ticks(ax, extent)
    C.panel_title(ax, "abc"[j], f"{C.BASIN_LABEL[basin]}  ({len(p)} gauges)", fontsize=C.FONT, fontweight="bold")
    if j == 0:
        ax.text(-0.17, 0.5, "Elevation", transform=ax.transAxes, rotation=90, ha="center", va="center",
                fontsize=C.FONT, fontweight="bold")
    row_axes[0].append(ax)

    # (d-f) HYPER-P, (g-i) HYPER-P - conventional
    for i, (field, cmap, norm, title) in enumerate((
            (eo, pc, pn, "HYPER-P"),
            (eo - conv, dc, dn, "H − E"))):
        ax = fig.add_axes(box(i + 1, j), projection=M.PC)
        M.basemap(ax, extent, lakes=False)
        ax.pcolormesh(lon, lat, field, cmap=cmap, norm=norm, shading="nearest", transform=M.PC,
                      rasterized=True, zorder=2)
        for seg in d["main"] + d["trib"]:
            ax.plot(seg[:, 0], seg[:, 1], color=C.INK2, lw=0.35, alpha=0.8,
                    transform=M.PC, zorder=4)
        M.draw_outline(ax, d, lw=0.6)
        M.style_frame(ax)
        M.inner_ticks(ax, extent)
        C.panel_title(ax, "defghi"[3 * i + j], fontsize=C.FONT)
        if j == 0:      # row title, once per row
            ax.text(-0.17, 0.5, title, transform=ax.transAxes, rotation=90, ha="center", va="center",
                    fontsize=C.FONT, fontweight="bold")
        row_axes[i + 1].append(ax)

    # (j-l) mean monthly basin-mean precipitation
    ax = fig.add_axes(box(3, j, LINE_H))
    for forcing in ("EO", "EMO/CHIRPS"):
        v = mon[(mon.basin == basin) & (mon.forcing == forcing)].sort_values("month")
        ax.plot(v.month, v.p_mm, "-", marker="o", ms=2.4, color=C.FORCING_COLOR[forcing], lw=1.0,
                label=f"{C.forcing_name(forcing, basin)} ({ann[(basin, forcing)]:.0f} mm yr$^{{-1}}$)")
    ax.set_xticks(range(1, 13))
    ax.set_xticklabels("JFMAMJJASOND")
    ax.set_xlim(0.5, 12.5)
    ax.set_ylim(0, 230)
    C.hgrid(ax)
    if j == 0:
        ax.set_ylabel("Basin mean\n(mm month$^{-1}$)")
    else:
        ax.set_yticklabels([])
    ax.legend(loc="upper left" if basin != "tugela" else "upper center", fontsize=5.6, handlelength=1.2)
    C.panel_title(ax, "jkl"[j], fontsize=C.FONT)

M.colorbar_right(fig, row_axes[0][-1], plt.cm.ScalarMappable(norm=M.ELEV_NORM, cmap=M.ELEV_CMAP),
                 M.ELEV_BOUNDS, "Elevation (m a.s.l.)")
cb = M.colorbar_right(fig, row_axes[1][-1], plt.cm.ScalarMappable(norm=pn, cmap=pc), P_LEV,
                      "Precipitation (mm yr$^{-1}$)", extend="both")
M.colorbar_right(fig, row_axes[2][-1], plt.cm.ScalarMappable(norm=dn, cmap=dc), D_LEV,
                 "Difference (mm yr$^{-1}$)", extend="both")
C.save_figure(fig, "figA1_study_area_precipitation")
