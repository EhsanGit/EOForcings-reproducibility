#!/usr/bin/env python3
"""
delta_kge_spatial.py

Where do the key contrasts gain or lose discharge skill? For the four contrasts
of the maps (fig08: exp30 - exp10, exp40 - exp21, exp31 - exp30, exp68 - exp21)
and every basin, the gauge-wise dKGE is split by region and by size:
  region  Po: Alpine and pre-Alpine gauges north of 45.4 N against the rest
          (Apennines and plain); Rhine: Alpine Rhine and Swiss gauges south of
          47.8 N against the rest; Tugela: escarpment gauges west of 29.6 E
          against the rest
  size    gauges with a mean observed flow above the basin median ("large")
          against the others; Spearman correlation of dKGE with log mean flow
Simple geographic splits, used to describe the maps, not as a regionalisation.

Inputs:  <analysis>/kge_gauges_window_1km.csv, <process>/gauge_coordinates.csv
Outputs: <process>/delta_kge_spatial_1km.csv (not replaced unless --overwrite)

Usage:
  python delta_kge_spatial.py --analysis <restored analysis> --process <process folder>

Author: Ehsan Modiri - UFZ
Date: 2026-10-21
"""

import argparse
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

CONTRASTS = [("exp30", "exp10"), ("qcalH", "qcalE"), ("exp31", "exp30"), ("exp68", "qcalE")]
SPLIT = {"po": ("lat", 45.4, "Alpine (N of 45.4 N)"), "rhine": ("lat", 47.8, "Alpine (S of 47.8 N)"),
         "tugela": ("lon", 29.6, "escarpment (W of 29.6 E)")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis", required=True)
    ap.add_argument("--out", default=None, help="output folder (default: --process)")
    ap.add_argument("--process", required=True)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    path = os.path.join(a.out or a.process, "delta_kge_spatial_1km.csv")
    if os.path.exists(path) and not a.overwrite:
        raise SystemExit(f"{path} exists")
    g = pd.read_csv(os.path.join(a.analysis, "kge_gauges_window_1km.csv"))
    xy = pd.read_csv(os.path.join(a.process, "gauge_coordinates.csv")).set_index(["basin", "station"])
    rows = []
    for ea, eb in CONTRASTS:
        for basin, (col, thr, name) in SPLIT.items():
            x = g[(g.experiment == ea) & (g.basin == basin)].set_index("station").kge
            y = g[(g.experiment == eb) & (g.basin == basin)].set_index("station").kge
            s = x.index.intersection(y.index)
            d = (x.loc[s] - y.loc[s]).dropna()
            c = xy.loc[[(basin, i) for i in d.index]]
            inreg = (c[col] < thr) if basin in ("rhine", "tugela") else (c[col] > thr)
            inreg = inreg.to_numpy()
            large = (c.average > c.average.median()).to_numpy()
            rho, p = spearmanr(d.to_numpy(), np.log(c.average.to_numpy()))
            rows.append(dict(experiment=ea, reference=eb, basin=basin, region=name,
                             n_region=int(inreg.sum()), median_region=np.median(d[inreg]),
                             n_rest=int((~inreg).sum()), median_rest=np.median(d[~inreg]),
                             median_large=np.median(d[large]), median_small=np.median(d[~large]),
                             spearman_logq=rho, spearman_p=p))
    out = pd.DataFrame(rows)
    out.to_csv(path, index=False)
    pd.set_option("display.width", 250)
    print(out.round(3).to_string(index=False))
    print(f"-> {path}")


if __name__ == "__main__":
    main()
