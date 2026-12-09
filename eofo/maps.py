"""Shared map helpers for the basin maps of the EO forcings study (figA1_..., figE3_...).
The style follows Figure 1 of the multi-scale intercomparison paper
(tier2_benchmarking/src/roi/plot_basin_overview.py, basin_style.py): every basin
panel has the same box size, the extent is widened around the basin to the box
aspect (with the cos(latitude) factor, so the basins keep their shape), inward
coordinate ticks, hillshaded DEM with discrete elevation classes, black basin
outline, main stem dark blue, main tributaries medium blue, rivers outside the
basin soft grey, and a scale bar.

The basin outline is the 1 km model mask (basin_masks_1km.npz), so the outline,
the precipitation fields and the gauges refer to the same domain. Main stem and
tributaries come from HydroRIVERS v1.0: the main stem is the MAIN_RIV of the reach
with the largest upstream area in the basin, and the main tributaries are the
reaches inside the basin whose upstream area exceeds TRIB_FRACTION of the basin
area. Rivers outside the basin are the Natural Earth 10 m centre lines.

Inputs:
  data/gis/cache_<basin>.npz      basin-masked DEM (1/256 deg), outline rings and river lines,
                                  made by load_basin() from the original layers below
  data/basins/basin_masks_1km.npz 1 km model masks
  Original layers (not distributed; only needed to rebuild a cache), in data/gis/:
  dem_po.tif, dem_rhine.tif, dem_tugela.tif           DEM, WGS84, 1/512 deg
  hydrorivers_po_clip.shp, hydrorivers_tugela_clip.shp HydroRIVERS v1.0 clips
  hydrorivers_eu/HydroRIVERS_v10_eu_shp/              HydroRIVERS v1.0 Europe (Rhine)
  rivers_10m_global.shp                               Natural Earth 10 m rivers
  If neither the cache nor the original layers are present, the maps are drawn without
  relief and rivers (flat basin colour, outline only) and a note is printed.
Outputs: data/gis/cache_<basin>.npz (only if the original layers are present)

Author: Ehsan Modiri - UFZ
Date: 2026-10-27 (repository version 2026-12-09)
"""

import numpy as np
import shapefile
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.colors import BoundaryNorm, ListedColormap, LightSource
from PIL import Image
import pyproj
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.mpl.ticker import LongitudeFormatter, LatitudeFormatter

from eofo import common as C
from eofo.paths import GIS_DIR, data_file
PC = ccrs.PlateCarree()

DEM_FILE = {"po": "dem_po.tif", "rhine": "dem_rhine.tif", "tugela": "dem_tugela.tif"}
HYDRORIVERS = {
    "po": GIS_DIR / "hydrorivers_po_clip.shp",
    "rhine": GIS_DIR / "hydrorivers_eu" / "HydroRIVERS_v10_eu_shp" / "HydroRIVERS_v10_eu.shp",
    "tugela": GIS_DIR / "hydrorivers_tugela_clip.shp",
}
RIVERS_NE = GIS_DIR / "rivers_10m_global.shp"
TRIB_FRACTION = 0.02      # main tributaries: upstream area above 2 % of the basin area
DEM_STEP = 2              # DEM read every 2nd pixel (1/256 deg, about 400 m)
BOX_ASPECT = 1.2          # width / height of every basin map box

LAND_COLOR = "#f8fafc"
OCEAN_COLOR = "#bfdbfe"
LAKE_COLOR = "#60a5fa"
LAKE_EDGE_COLOR = "#1d4ed8"
COASTLINE_COLOR = "#334155"
MAIN_COLOR = "#1d4ed8"
TRIB_COLOR = "#2563eb"
OUTSIDE_COLOR = "#94a3b8"

ELEV_BOUNDS = [0, 100, 250, 500, 800, 1200, 1700, 2300, 3000, 4000]
ELEV_COLORS = ["#d2f5e0", "#d9f7bf", "#a8cf74", "#6e9f5c", "#86a64f", "#d7c84e", "#cb8426", "#8a4a30", "#a28f81"]
ELEV_CMAP = ListedColormap(ELEV_COLORS)
ELEV_NORM = BoundaryNorm(ELEV_BOUNDS, ELEV_CMAP.N)


# ------------------------------------------------------------------ geometry
def fit_extent(bounds, box_aspect, margin=0.06):
    """(lon0, lon1, lat0, lat1) widened around the basin so that the map fills a box of
    physical width/height box_aspect without distorting the basin (cos(lat) factor)."""
    lon0, lon1, lat0, lat1 = bounds
    coslat = np.cos(np.deg2rad((lat0 + lat1) / 2))
    w = (lon1 - lon0) * coslat * (1 + 2 * margin)
    h = (lat1 - lat0) * (1 + 2 * margin)
    if w / h < box_aspect:
        w = h * box_aspect
    else:
        h = w / box_aspect
    cx, cy = (lon0 + lon1) / 2, (lat0 + lat1) / 2
    return [cx - w / coslat / 2, cx + w / coslat / 2, cy - h / 2, cy + h / 2]


def basin_bounds(basin):
    geo = np.load(data_file("basins", "basin_masks_1km.npz"))
    lat, lon, m = geo[f"{basin}_lat"], geo[f"{basin}_lon"], geo[f"{basin}_mask"]
    r, c = np.where(m > 0)
    d = abs(lon[1] - lon[0]) / 2
    return lon[c].min() - d, lon[c].max() + d, lat[r].min() - d, lat[r].max() + d


def _outline(lat, lon, m):
    """Closed outline rings of the 1 km mask (cell edges)."""
    d = abs(lon[1] - lon[0])
    lon_e = np.concatenate([[lon[0] - d / 2], lon + d / 2])
    lat_e = np.concatenate([[lat[0] + d / 2], lat - d / 2])
    fig = plt.figure()
    cs = plt.contour(np.arange(len(lon) + 2), np.arange(len(lat) + 2),
                     np.pad((m > 0).astype(float), 1), levels=[0.5])
    rings = []
    for path in cs.get_paths():
        for poly in path.to_polygons():
            if len(poly) < 4:
                continue
            # contour index space (padded array) -> cell-edge coordinates
            xs = np.interp(poly[:, 0] - 0.5, np.arange(len(lon) + 1), lon_e)
            ys = np.interp(poly[:, 1] - 0.5, np.arange(len(lat) + 1), lat_e)
            rings.append(np.column_stack([xs, ys]))
    plt.close(fig)
    rings.sort(key=len, reverse=True)
    return rings[:1] + [r for r in rings[1:] if len(r) > 20]


def _read_dem(basin):
    Image.MAX_IMAGE_PIXELS = None
    im = Image.open(GIS_DIR / DEM_FILE[basin])
    dx = im.tag_v2[33550][0]
    lon0, lat0 = im.tag_v2[33922][3], im.tag_v2[33922][4]
    nodata = float(im.tag_v2.get(42113, -9999))
    a = np.array(im, dtype=float)[::DEM_STEP, ::DEM_STEP]
    a[a <= nodata + 1] = np.nan
    a[a < -50] = np.nan
    step = dx * DEM_STEP
    lon = lon0 + (np.arange(a.shape[1]) + 0.5) * step
    lat = lat0 - (np.arange(a.shape[0]) + 0.5) * step
    return a, lon, lat


def _inside_mask(lon, lat, geo_lat, geo_lon, m):
    """True where a DEM pixel centre falls in a 1 km model cell of the basin."""
    d = abs(geo_lon[1] - geo_lon[0])
    ic = np.floor((lon - (geo_lon[0] - d / 2)) / d).astype(int)
    ir = np.floor(((geo_lat[0] + d / 2) - lat) / d).astype(int)
    okc = (ic >= 0) & (ic < len(geo_lon))
    okr = (ir >= 0) & (ir < len(geo_lat))
    inside = np.zeros((len(lat), len(lon)), bool)
    sub = m[np.ix_(np.clip(ir, 0, len(geo_lat) - 1), np.clip(ic, 0, len(geo_lon) - 1))] > 0
    inside[np.ix_(okr, okc)] = sub[np.ix_(okr, okc)]
    return inside


def _point_in_mask(x, y, geo_lat, geo_lon, m):
    d = abs(geo_lon[1] - geo_lon[0])
    ic = int(np.floor((x - (geo_lon[0] - d / 2)) / d))
    ir = int(np.floor(((geo_lat[0] + d / 2) - y) / d))
    return 0 <= ic < len(geo_lon) and 0 <= ir < len(geo_lat) and m[ir, ic] > 0


def _hydrorivers(basin, bounds, geo_lat, geo_lon, m):
    """Main stem and main tributaries inside the basin from HydroRIVERS."""
    path = HYDRORIVERS[basin]
    kw = {}
    if not path.with_suffix(".shx").exists():
        kw = dict(shp=open(path, "rb"), dbf=open(path.with_suffix(".dbf"), "rb"))
        sf = shapefile.Reader(**kw)
    else:
        sf = shapefile.Reader(str(path))
    area_basin = (m > 0).sum() * (111.32 * abs(geo_lon[1] - geo_lon[0])) ** 2 * \
        np.cos(np.deg2rad(np.mean(geo_lat)))
    lon0, lon1, lat0, lat1 = bounds
    keep = []
    for i, rec in enumerate(sf.iterRecords(fields=["HYRIV_ID", "NEXT_DOWN", "UPLAND_SKM"])):
        if rec[2] < TRIB_FRACTION * area_basin:
            continue
        keep.append((i, rec[0], rec[1], rec[2]))
    reach = {}
    for i, rid, down, up in keep:
        pts = np.array(sf.shape(i).points)
        mid = pts[len(pts) // 2]
        if not (lon0 <= mid[0] <= lon1 and lat0 <= mid[1] <= lat1):
            continue
        if _point_in_mask(mid[0], mid[1], geo_lat, geo_lon, m):
            reach[rid] = (down, up, pts)
    # main stem: from the outlet reach upstream, always to the inflow with the largest area
    upstream = {}
    for rid, (down, up, _) in reach.items():
        upstream.setdefault(down, []).append((up, rid))
    rid = max(reach, key=lambda r: reach[r][1])
    main_ids = set()
    while rid is not None:
        main_ids.add(rid)
        ups = upstream.get(rid)
        rid = max(ups)[1] if ups else None
    main_lines = [reach[r][2] for r in reach if r in main_ids]
    trib_lines = [reach[r][2] for r in reach if r not in main_ids]
    return main_lines, trib_lines


def _outside_rivers(extent, geo_lat, geo_lon, m):
    sf = shapefile.Reader(str(RIVERS_NE))
    lon0, lon1, lat0, lat1 = extent
    out = []
    for shp in sf.shapes():
        b = shp.bbox
        if b[2] < lon0 or b[0] > lon1 or b[3] < lat0 or b[1] > lat1:
            continue
        pts = np.array(shp.points)
        parts = list(shp.parts) + [len(pts)]
        for k in range(len(parts) - 1):
            seg = pts[parts[k]:parts[k + 1]]
            mid = seg[len(seg) // 2]
            if not _point_in_mask(mid[0], mid[1], geo_lat, geo_lon, m):
                out.append(seg)
    return out


def load_basin(basin, extent):
    """Masked DEM, outline rings and river lines of a basin (cached in data/gis/)."""
    cache = GIS_DIR / f"cache_{basin}.npz"
    if cache.exists():
        z = np.load(cache, allow_pickle=True)
        d = {k: z[k] for k in z.files}
        for k in ("rings", "main", "trib", "outside"):
            d[k] = list(d[k])
        return d
    geo = np.load(data_file("basins", "basin_masks_1km.npz"))
    geo_lat, geo_lon, m = geo[f"{basin}_lat"], geo[f"{basin}_lon"], geo[f"{basin}_mask"]
    if not (GIS_DIR / DEM_FILE[basin]).exists():
        return _without_layers(basin, geo_lat, geo_lon, m)
    dem, lon, lat = _read_dem(basin)
    inside = _inside_mask(lon, lat, geo_lat, geo_lon, m)
    dem = np.where(inside, dem, np.nan)
    keep_r = np.where(inside.any(1))[0]
    keep_c = np.where(inside.any(0))[0]
    dem = dem[keep_r[0]:keep_r[-1] + 1, keep_c[0]:keep_c[-1] + 1]
    lon, lat = lon[keep_c[0]:keep_c[-1] + 1], lat[keep_r[0]:keep_r[-1] + 1]
    rings = _outline(geo_lat, geo_lon, m)
    main, trib = _hydrorivers(basin, basin_bounds(basin), geo_lat, geo_lon, m)
    outside = _outside_rivers(extent, geo_lat, geo_lon, m)
    d = dict(dem=dem, lon=lon, lat=lat)
    np.savez_compressed(cache, dem=dem, lon=lon, lat=lat,
                        rings=np.array(rings, dtype=object), main=np.array(main, dtype=object),
                        trib=np.array(trib, dtype=object), outside=np.array(outside, dtype=object))
    d.update(rings=rings, main=main, trib=trib, outside=outside)
    return d


def _without_layers(basin, geo_lat, geo_lon, m):
    """Fallback when neither data/gis/cache_<basin>.npz nor the original layers exist:
    a flat field on the 1 km mask (no relief), the outline, and no rivers."""
    print(f"note: no GIS layers for {basin} in {GIS_DIR}; map drawn without relief and rivers")
    r, c = np.where(m > 0)
    dem = np.where(m > 0, 50.0, np.nan)[r.min():r.max() + 1, c.min():c.max() + 1]
    return dict(dem=dem, lon=geo_lon[c.min():c.max() + 1], lat=geo_lat[r.min():r.max() + 1],
                rings=_outline(geo_lat, geo_lon, m), main=[], trib=[], outside=[])


# ------------------------------------------------------------------ drawing
def dem_extent(d):
    s = abs(d["lon"][1] - d["lon"][0]) / 2
    return (d["lon"][0] - s, d["lon"][-1] + s, d["lat"][-1] - s, d["lat"][0] + s)


def hillshade_rgba(dem, vert_exag=60):
    """Discrete elevation colours shaded by the relief; transparent outside the basin."""
    ls = LightSource(azdeg=315, altdeg=45)
    filled = np.clip(np.where(np.isnan(dem), np.nanmin(dem), dem), 0, None)
    rgb = ls.shade(filled, cmap=ELEV_CMAP, norm=ELEV_NORM, blend_mode="soft", vert_exag=vert_exag, dx=1, dy=1)
    rgb[np.isnan(dem)] = (0, 0, 0, 0)
    return rgb


def grey_hillshade_rgba(dem, alpha=0.45, vert_exag=60):
    """Grey relief shading, semi-transparent, only inside the basin."""
    ls = LightSource(azdeg=315, altdeg=45)
    filled = np.where(np.isnan(dem), np.nanmin(dem), dem)
    hs = ls.hillshade(filled, vert_exag=vert_exag, dx=1, dy=1)
    rgba = np.zeros(dem.shape + (4,))
    rgba[..., :3] = (0.35 + 0.6 * hs)[..., None]
    rgba[..., 3] = alpha
    rgba[np.isnan(dem)] = 0
    return rgba


def basemap(ax, extent, lakes=True):
    ax.set_extent(extent, crs=PC)
    ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor=OCEAN_COLOR, edgecolor="none", zorder=0)
    ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor=LAND_COLOR, edgecolor="none", zorder=0)
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=0.4, edgecolor=COASTLINE_COLOR, zorder=1)
    if lakes:
        ax.add_feature(cfeature.LAKES.with_scale("10m"), facecolor=LAKE_COLOR, edgecolor=LAKE_EDGE_COLOR,
                       linewidth=0.3, zorder=6)


def draw_rivers(ax, d, main_lw=1.1, trib_lw=0.55, outside=True, alpha=1.0):
    if outside:
        for seg in d["outside"]:
            ax.plot(seg[:, 0], seg[:, 1], color=OUTSIDE_COLOR, lw=0.4, alpha=0.7, transform=PC, zorder=3)
    for seg in d["trib"]:
        ax.plot(seg[:, 0], seg[:, 1], color=TRIB_COLOR, lw=trib_lw, alpha=0.9 * alpha, transform=PC, zorder=4)
    for seg in d["main"]:
        ax.plot(seg[:, 0], seg[:, 1], color=MAIN_COLOR, lw=main_lw, alpha=alpha, transform=PC, zorder=5)


def draw_outline(ax, d, lw=0.7, color="black", zorder=7):
    for ring in d["rings"]:
        ax.plot(ring[:, 0], ring[:, 1], color=color, lw=lw, transform=PC, zorder=zorder)


def style_frame(ax):
    ax.set_aspect("auto")
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.6)
        sp.set_edgecolor("black")


def inner_ticks(ax, extent, labels=True, nbins=4):
    """Inward coordinate ticks on all four sides, labelled on the bottom and left."""
    loc_x = mticker.MaxNLocator(nbins=nbins, steps=[1, 2, 5])
    loc_y = mticker.MaxNLocator(nbins=nbins, steps=[1, 2, 5])
    xt = [t for t in loc_x.tick_values(extent[0], extent[1]) if extent[0] < t < extent[1]]
    yt = [t for t in loc_y.tick_values(extent[2], extent[3]) if extent[2] < t < extent[3]]
    ax.set_xticks(xt, crs=PC)
    ax.set_yticks(yt, crs=PC)
    ax.xaxis.set_major_formatter(LongitudeFormatter(number_format=".0f", degree_symbol="°"))
    ax.yaxis.set_major_formatter(LatitudeFormatter(number_format=".0f", degree_symbol="°"))
    ax.tick_params(axis="both", which="major", direction="in", length=2.5, width=0.5, pad=2,
                   labelsize=C.FONT_SMALL - 0.7, top=True, right=True, labeltop=False, labelright=False,
                   labelbottom=labels, labelleft=labels)


def scale_bar(ax, extent, km=(0, 50, 100), y_frac=0.07, x_frac=0.05):
    """Scale bar in the lower-left corner, on a white background."""
    from matplotlib.patches import FancyBboxPatch
    lon0, lon1, lat0, lat1 = extent
    geod = pyproj.Geod(ellps="WGS84")
    y = lat0 + y_frac * (lat1 - lat0)
    x0 = lon0 + x_frac * (lon1 - lon0)
    xs = [x0] + [geod.fwd(x0, y, 90, k * 1000.0)[0] for k in km[1:]]
    th = 0.012 * (lat1 - lat0)
    ax.add_patch(FancyBboxPatch((x0 - 0.025 * (lon1 - lon0), y - 0.035 * (lat1 - lat0)),
                                xs[-1] - x0 + 0.12 * (lon1 - lon0), 0.115 * (lat1 - lat0),
                                boxstyle="round,pad=0,rounding_size=0.01", fc="white", ec="none", alpha=0.85,
                                transform=PC, zorder=9))
    ax.plot(xs, [y] * len(xs), color="black", lw=0.8, transform=PC, zorder=10)
    for x, k in zip(xs, km):
        ax.plot([x, x], [y - th, y + th], color="black", lw=0.7, transform=PC, zorder=10)
        ax.text(x, y + 1.6 * th, f"{k}", ha="center", va="bottom", fontsize=5.0, transform=PC, zorder=10)
    ax.text(xs[-1] + 0.025 * (lon1 - lon0), y, "km", ha="left", va="center", fontsize=5.0, transform=PC, zorder=10)


SCALE_KM = {"po": (0, 50, 100), "rhine": (0, 100, 200), "tugela": (0, 25, 50)}


def colorbar_right(fig, ax, mappable, ticks, label, width=0.012, pad=0.008, extend="neither"):
    """Vertical colour bar exactly as tall as the map box of ax."""
    p = ax.get_position()
    cax = fig.add_axes([p.x1 + pad, p.y0, width, p.height])
    cb = fig.colorbar(mappable, cax=cax, ticks=ticks, extend=extend, extendfrac=0.04)
    C.style_colorbar(cb, label)
    cb.ax.tick_params(labelsize=C.FONT_SMALL - 0.5)
    return cb
