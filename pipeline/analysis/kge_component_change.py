#!/usr/bin/env python3
"""
kge_component_change.py

Which KGE component drives each paired change in discharge KGE? For the 150
contrasts of significance_analysis.py (each EO-target run against its reference,
the forcing contrasts, PD - SPAEF and EO - EMO-1/CHIRPS within families), per basin:

  median_dr, median_dalpha, median_dbeta      paired change of r, alpha, beta (a - b)
  median_dalpha_star, median_dbeta_star       paired change of the closeness-to-one scores
                                              alpha* = exp(-|ln alpha|), beta* = exp(-|ln beta|) (WRR2)
  median_c_r, median_c_alpha, median_c_beta   change of each component's squared distance to
                                              the ideal point, c_k = (x_b,k - 1)^2 - (x_a,k - 1)^2
                                              (positive: component k moved towards 1 in run a)
  share_r, share_alpha, share_beta            share of gauges where component k has the largest
                                              |c_k|, i.e. dominates the change of the Euclidean
                                              distance that defines the KGE
  dominant                                    component with the largest share
  better, same, worse                         share of gauges with dKGE > +0.10, within +-0.10,
                                              < -0.10 (tolerance band as in WRR2)

Inputs:  <analysis>/kge_gauges_window_1km.csv (gauge_kge_table.py)
Outputs: <out>/kge_component_change_1km.csv (not replaced unless --overwrite)

Usage:
  python kge_component_change.py --analysis <restored analysis folder> --out <new folder>

Author: Ehsan Modiri - UFZ
Date: 2026-10-21
"""

import argparse
import os

import numpy as np
import pandas as pd

from significance_analysis import BASINS, contrasts

ANALYSIS = "/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings/analysis_exp40_restored_20261021"
COMP = {"r": "kge_r", "alpha": "kge_alpha", "beta": "kge_beta"}
TOL = 0.10


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis", default=ANALYSIS)
    ap.add_argument("--out", required=True)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    path = os.path.join(a.out, "kge_component_change_1km.csv")
    if os.path.exists(path) and not a.overwrite:
        raise SystemExit(f"{path} exists")
    g = pd.read_csv(os.path.join(a.analysis, "kge_gauges_window_1km.csv"))
    rows = []
    for family, ea, eb in contrasts():
        for basin in BASINS:
            x = g[(g.experiment == ea) & (g.basin == basin)].set_index("station")
            y = g[(g.experiment == eb) & (g.basin == basin)].set_index("station")
            s = x.index.intersection(y.index)
            x, y = x.loc[s], y.loc[s]
            ok = np.isfinite(x.kge - y.kge)
            x, y = x[ok], y[ok]
            d = x.kge - y.kge
            row = dict(family=family, experiment=ea, reference=eb, basin=basin, n_gauges=len(d),
                       median_dkge=d.median(), better=(d > TOL).mean(), same=(d.abs() <= TOL).mean(),
                       worse=(d < -TOL).mean())
            c = {}
            for k, col in COMP.items():
                row[f"median_d{k}"] = (x[col] - y[col]).median()
                if k != "r":
                    star = lambda v: np.exp(-np.abs(np.log(v.where(v > 0))))
                    row[f"median_d{k}_star"] = (star(x[col]) - star(y[col])).median()
                c[k] = (y[col] - 1) ** 2 - (x[col] - 1) ** 2
                row[f"median_c_{k}"] = c[k].median()
            cc = pd.DataFrame(c)
            dom = cc.abs().idxmax(axis=1)
            for k in COMP:
                row[f"share_{k}"] = (dom == k).mean()
            row["dominant"] = max(COMP, key=lambda k: row[f"share_{k}"])
            rows.append(row)
    out = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    out.to_csv(path, index=False)
    pd.set_option("display.width", 250)
    print(out.round(3).to_string(index=False))
    print(f"-> {path}")


if __name__ == "__main__":
    main()
