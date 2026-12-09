"""Shared Europe map for the Europe 2x2 figures (figG1_..., figG2_...): Lambert azimuthal
equal-area centred on Europe, cropped to the area with GRDC gauges (lon -11..33, lat 35.5..71),
ocean, land, lakes, borders and coastline in the colours of eofo/maps.py, dashed 10 degree
graticule labelled on the left and bottom, black frame. All map boxes have the same aspect.

Author: Ehsan Modiri - UFZ
Date: 2026-11-23 (repository version 2026-12-09)
"""
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import numpy as np

from eofo import common as C
from eofo import maps as M

PROJ = ccrs.LambertAzimuthalEqualArea(central_longitude=10, central_latitude=53)
LON0, LON1, LAT0, LAT1 = -11, 33, 35.5, 71


def _extent():
    lon = np.r_[np.linspace(LON0, LON1, 200), np.full(200, LON1), np.linspace(LON1, LON0, 200), np.full(200, LON0)]
    lat = np.r_[np.full(200, LAT0), np.linspace(LAT0, LAT1, 200), np.full(200, LAT1), np.linspace(LAT1, LAT0, 200)]
    xy = PROJ.transform_points(M.PC, lon, lat)
    x0, x1, y0, y1 = xy[:, 0].min(), xy[:, 0].max(), xy[:, 1].min(), xy[:, 1].max()
    pad = 0.01 * (x1 - x0)
    return [x0 - pad, x1 + pad, y0 - pad, y1 + pad]


EXT = _extent()
ASPECT = (EXT[1] - EXT[0]) / (EXT[3] - EXT[2])


def europe(ax, labels=True):
    ax.set_extent(EXT, crs=PROJ)
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor=M.OCEAN_COLOR, edgecolor="none", zorder=0)
    ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor=M.LAND_COLOR, edgecolor="none", zorder=0)
    ax.add_feature(cfeature.LAKES.with_scale("50m"), facecolor=M.OCEAN_COLOR, edgecolor="none", zorder=0.5)
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), linewidth=0.25, edgecolor=M.OUTSIDE_COLOR, zorder=1)
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), linewidth=0.35, edgecolor=M.COASTLINE_COLOR, zorder=1)
    gl = ax.gridlines(crs=M.PC, xlocs=range(-20, 61, 10), ylocs=range(30, 81, 10), linewidth=0.3,
                      color="#9ca3af", alpha=0.6, linestyle=(0, (2, 2)), draw_labels=labels,
                      x_inline=False, y_inline=False, zorder=1.5)
    if labels:
        gl.top_labels = gl.right_labels = False
        gl.xlabel_style = gl.ylabel_style = {"size": C.FONT_SMALL - 0.7, "color": C.INK2}
        gl.xpadding = gl.ypadding = 2
        gl.rotate_labels = False
    M.style_frame(ax)


def corner(ax, text, x, y, ha, va):
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=5.4, zorder=12, linespacing=1.25,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none", alpha=0.9))


def minus(s):
    """Typographic minus for numbers only (product names keep their hyphen)."""
    return s.replace("-", "−")
