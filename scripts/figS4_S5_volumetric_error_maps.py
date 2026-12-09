"""Figs. S4 and S5 of the Supplement: volumetric error of daily discharge at the gauges,
for comparison with the KGE-based results.
  PBIAS = 100 (beta - 1), beta = mu_s / mu_o; |PBIAS| is the volumetric error
  beta* = exp(-|ln beta|) (closeness of the volume to the observed one)
Maps of PBIAS with HYPER-P (H), with EMO-1/CHIRPS (E) and of |PBIAS(E)| - |PBIAS(H)|
(positive: the H run is closer to the observed volume), for Default (Fig. S4) and
Q-cal (Fig. S5). The tables give PBIAS per gauge, its medians per run and basin
(gauges evaluated by every run) and the forcing comparison of each configuration
(H - E) judged by KGE and by the volumetric error.

Inputs:  data/basins/kge_gauges_window_1km.csv, gauge_coordinates.csv, basin_masks_1km.npz,
         data/gis/ (relief and rivers, see eofo/maps.py)
Outputs: output/figures/figS4_volumetric_error_maps_default.png,
         output/figures/figS5_volumetric_error_maps_qcal.png,
         output/tables/volumetric_gauges_1km.csv, volumetric_summary_1km.csv,
         forcing_pairs_kge_vs_volume_1km.csv

Author: Ehsan Modiri - UFZ
Date: 2026-11-05 (updated 2026-12-04)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy.stats import wilcoxon

from eofo import common as C
from eofo import maps as M
from eofo.paths import FIG_DIR, TABLE_DIR

DATA = TABLE_DIR
FIGS = FIG_DIR
NAMES = {"default": "figS4_volumetric_error_maps_default", "qcal": "figS5_volumetric_error_maps_qcal"}


def save(fig, name):
    fig.savefig(FIGS / f"{name}.png", dpi=250, bbox_inches="tight", pad_inches=0.03)
    print(f"Saved: {FIGS / name}.png")


C.apply_house_style()
g = C.load_gauges().copy()
g["pbias"] = 100 * (g.kge_beta - 1)
g["abs_pbias"] = g.pbias.abs()
g["beta_star"] = np.exp(-np.abs(np.log(g.kge_beta)))
g[["experiment", "basin", "station", "kge", "kge_beta", "pbias", "abs_pbias", "beta_star"]].to_csv(
    DATA / "volumetric_gauges_1km.csv", index=False)

ORDER = ["exp30", "exp10", "qcalH", "qcalE"] + C.calibrated()
rows = []
for b in C.BASINS:
    st = C.common_stations(g, ORDER, b)
    m = g[(g.basin == b) & g.station.isin(st)].groupby("experiment")
    for e in ORDER:
        x = m.get_group(e)
        rows.append(dict(experiment=e, run=C.run_label(e), basin=b, n=len(x), median_kge=x.kge.median(),
                         median_beta=x.kge_beta.median(), median_pbias=x.pbias.median(),
                         median_abs_pbias=x.abs_pbias.median(), median_beta_star=x.beta_star.median(),
                         share_within_10=(x.abs_pbias <= 10).mean()))
summary = pd.DataFrame(rows)
summary.to_csv(DATA / "volumetric_summary_1km.csv", index=False)

# H - E for the same configuration: KGE and volumetric error side by side
pairs = []
for e_h in [e for e in ORDER if C.DESIGN[e][1] == "EO"]:
    e_e = {"exp30": "exp10", "qcalH": "qcalE"}[e_h] if e_h in ("exp30", "qcalH") else f"exp{e_h[3]}{int(e_h[4]) + 4}"
    for b in C.BASINS:
        k = C.paired(g, e_h, e_e, b)
        v = C.paired(g, e_h, e_e, b, col="abs_pbias")
        dv = -v.d                      # positive: H has the smaller volumetric error
        pairs.append(dict(run=C.run_name(e_h), exp_h=e_h, exp_e=e_e, basin=b, n=len(k),
                          median_dkge=k.d.median(), share_h_better_kge=(k.d > 0).mean(),
                          median_dabs_pbias=dv.median(), share_h_better_volume=(dv > 0).mean(),
                          p_volume=wilcoxon(dv).pvalue if len(dv) > 5 else np.nan))
pairs = pd.DataFrame(pairs)
pairs.to_csv(DATA / "forcing_pairs_kge_vs_volume_1km.csv", index=False)

# --- Figs. S4 and S5: maps of PBIAS with H, with E and the change of the volumetric error -
xy = C.load_proc("gauge_coordinates.csv").set_index(["basin", "station"])


def scale(levels, cm):
    cols = plt.get_cmap(cm)(np.linspace(0.05, 0.95, len(levels) + 1))
    h = len(levels) // 2
    cmap = ListedColormap(list(cols[1:h]) + [C.COLOR_SAME] + list(cols[h + 1:-1]))
    cmap.set_under(cols[0]); cmap.set_over(cols[-1])
    return cmap, BoundaryNorm(levels, cmap.N)


LEV = [-50, -30, -20, -10, -5, 5, 10, 20, 30, 50]
SCALES = {"bias": scale(LEV, "BrBG"), "diff": scale(LEV, "RdBu")}
basins = {}
for b in C.BASINS:
    extent = M.fit_extent(M.basin_bounds(b), M.BOX_ASPECT)
    d = M.load_basin(b, extent)
    basins[b] = (extent, d, M.grey_hillshade_rgba(d["dem"], alpha=0.45))
ROW_Y = (0.69, 0.375, 0.035)
for eh, ee, title in (("exp30", "exp10", "Default"), ("qcalH", "qcalE", "Q-cal")):
    fig = plt.figure(figsize=(C.WIDTH, 5.4))   # boxes keep M.BOX_ASPECT (no stretching)
    rows = [(f"{title} (H)", "bias"), (f"{title} (E)", "bias"), ("H against E", "diff")]
    k = 0
    for i, (rt, kind) in enumerate(rows):
        for j, b in enumerate(C.BASINS):
            extent, d, shade = basins[b]
            ax = fig.add_axes([0.075 + j * 0.29, ROW_Y[i], 0.255, 0.255 * C.WIDTH / M.BOX_ASPECT / 5.4], projection=M.PC)
            M.basemap(ax, extent)
            ax.imshow(shade, origin="upper", extent=M.dem_extent(d), transform=M.PC, zorder=2)
            M.draw_rivers(ax, d, main_lw=0.7, trib_lw=0.35, alpha=0.55)
            M.draw_outline(ax, d, lw=0.6)
            ph = C.paired(g, eh, ee, b, col="pbias")
            if i < 2:
                v = ph.x if i == 0 else ph.y
                txt = f"median {v.median():+.0f} %\nwithin ±10 %: {100 * (v.abs() <= 10).mean():.0f} %"
            else:
                v = ph.y.abs() - ph.x.abs()
                txt = f"H closer at {100 * (v > 0).mean():.0f} %\nE closer at {100 * (v < 0).mean():.0f} %"
            cmap, norm = SCALES[kind]
            p = xy.loc[[(b, s) for s in ph.index]].assign(v=v.values).sort_values("average", ascending=False)
            ax.scatter(p.lon, p.lat, c=p.v, cmap=cmap, norm=norm, s=7 if b != "tugela" else 16, lw=0.25,
                       ec=C.INK, transform=M.PC, zorder=8)
            if i == 0:
                M.scale_bar(ax, extent, km=M.SCALE_KM[b])
            M.style_frame(ax)
            M.inner_ticks(ax, extent, labels=True)
            ax.text(0.97, 0.96, txt.replace("-", "−"), transform=ax.transAxes, ha="right", va="top", fontsize=5.0,
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85), zorder=9)
            C.panel_title(ax, "abcdefghi"[k], C.BASIN_LABEL[b] if i == 0 else "", fontsize=C.FONT,
                          fontweight="bold" if i == 0 else None)
            k += 1
        y0 = ROW_Y[i]
        fig.text(0.012, y0 + 0.135, rt, rotation=90, va="center", ha="center", fontsize=C.FONT)
    for kind, y, h, lab in (("bias", 0.375, 0.585, "PBIAS (%)\nbrown: less water than observed, green: more"),
                            ("diff", 0.035, 0.27, "|PBIAS(E)| − |PBIAS(H)| (pp)\nblue: H closer, red: E closer")):
        cmap, norm = SCALES[kind]
        cax = fig.add_axes([0.935, y, 0.013, h])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="vertical",
                          ticks=LEV, extend="both")
        C.style_colorbar(cb, lab)
    save(fig, NAMES[title.lower().replace('-', '')])

print(summary.groupby("basin").apply(lambda x: x.set_index("run").median_abs_pbias.round(1)).unstack(0).to_string())
print(pairs.round(3).to_string())
