"""Purpose: is one product, the mean of both, or a choice of product by place the better
recommendation for Europe? KGE in 2015-2022 (validation years) at the GRDC gauges of the Europe
2x2 runs, per parameter set:
  EMO-1, HYPER-P             single products
  Mean of both               daily discharge of the two runs averaged
  Choice by gauge            product with the higher KGE in 2007-2014 at that gauge
  Choice by neighbours       product preferred at the 10 nearest gauges of other river systems
                             (no information from the gauge itself: transfer to ungauged places)
  Best per gauge             upper limit (the better product in 2015-2022, not attainable)
Boxes: quartiles, whiskers 5th-95th percentile; numbers: medians.

Fig. F2 of the manuscript (fig:europe_ensemble).

Inputs:  data/europe/gauge_metrics_full.csv (pipeline/europe_2x2/analyse_full_allgauges.py;
         all gauges with >= 730 observed days in 2007-2022)
Outputs: output/figures/figG3_ensemble.png / .pdf

Author: Ehsan Modiri - UFZ
Date: 2026-11-23
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from eofo import common as C
from eofo import europe_map as E
from eofo.paths import data_file

C.apply_house_style()
d = pd.read_csv(data_file("europe", "gauge_metrics_full.csv"))
lat, lon = np.deg2rad(d.lat.values), np.deg2rad(d.lon.values)
xyz = np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
dist = 1 - xyz @ xyz.T

OPTS = ["EMO-1", "HYPER-P", "Mean of\nboth", "Choice by\ngauge", "Choice by\nneighbours", "Best\n(upper limit)"]
COLS = [C.COLOR_CONV, C.COLOR_EO, "#4477AA", "#66CCEE", "#66CCEE", C.MUTED]
fig, axs = plt.subplots(1, 2, figsize=(C.WIDTH, 2.6), sharey=True)
fig.subplots_adjust(left=0.08, right=0.99, bottom=0.27, top=0.9, wspace=0.06)
for ax, (p, lab) in zip(axs, (("p61", "Parameters of PD-SM+Q (H), calibrated with HYPER-P"),
                              ("p68", "Parameters of PD-SM+ET+Q (E), calibrated with EMO-1"))):
    e, h, m = d[f"kgeval_{p}_emo"], d[f"kgeval_{p}_hyperp"], d[f"kgeval_{p}_ens"]
    ok = (e.notna() & h.notna() & m.notna() & d[f"kgecal_{p}_emo"].notna() & d[f"kgecal_{p}_hyperp"].notna()).values
    pick_t = np.where(d[f"kgecal_{p}_hyperp"] > d[f"kgecal_{p}_emo"], h, e)
    better_h = (d[f"dkge_{p}"] > 0).values
    pick_n = np.empty(len(d))
    for i in range(len(d)):
        dd = dist[i].copy(); dd[d.root.values == d.root.values[i]] = np.inf
        nb = np.argsort(dd)[:10]
        pick_n[i] = h.iloc[i] if better_h[nb].mean() > 0.5 else e.iloc[i]
    vals = [e.values, h.values, m.values, pick_t, pick_n, np.maximum(e, h).values]
    for i, (v, c) in enumerate(zip(vals, COLS)):
        v = v[ok]
        C.boxplot(ax, v, i, c, filled=True)
        ax.text(i, 1.02, f"{np.median(v):.2f}", ha="center", va="bottom", fontsize=C.FONT_SMALL - 0.4)
    ax.axvline(5.5 - 1, color=C.MUTED, lw=0.4, ls=":")
    ax.set_xticks(range(len(OPTS))); ax.set_xticklabels(OPTS, fontsize=C.FONT_SMALL - 0.8)
    ax.set_ylim(-1.0, 1.12); ax.axhline(0, color=C.INK2, lw=0.5)
    C.hgrid(ax)
    C.panel_title(ax, "ab"[p == "p68"], lab, fontsize=C.FONT)
    if p == "p61":
        ax.text(0.99, 0.03, f"n = {ok.sum()} gauges, KGE 2015–2022; choices made from 2007–2014", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=5.4, color=C.INK2)
axs[0].set_ylabel("KGE")
C.save_figure(fig, "figG3_ensemble")
