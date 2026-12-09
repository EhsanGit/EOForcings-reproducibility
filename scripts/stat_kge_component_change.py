#!/usr/bin/env python3
"""Which KGE component drives each paired change in discharge KGE? For the 150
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

Inputs:  data/basins/kge_gauges_window_1km.csv
Outputs: output/tables/kge_component_change_1km.csv; the result is compared with the
         archived data/basins/kge_component_change_1km.csv, which the figures read

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-12-09)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from eofo.paths import TABLE_DIR, data_file
from stat_significance import BASINS, contrasts

COMP = {"r": "kge_r", "alpha": "kge_alpha", "beta": "kge_beta"}
TOL = 0.10


def main():
    path = TABLE_DIR / "kge_component_change_1km.csv"
    g = pd.read_csv(data_file("basins", "kge_gauges_window_1km.csv"))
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
    out.to_csv(path, index=False)
    pd.set_option("display.width", 250)
    print(out.round(3).to_string(index=False))
    print(f"-> {path}")
    ref = pd.read_csv(data_file("basins", "kge_component_change_1km.csv"))
    num = [c for c in out.columns if out[c].dtype.kind == "f" or c == "n_gauges"]
    diff = (out[num] - ref[num]).abs().max().max()
    same = (out[["experiment", "reference", "basin", "dominant"]].values == ref[["experiment", "reference", "basin", "dominant"]].values).all()
    print(f"largest absolute difference to data/basins/kge_component_change_1km.csv: {diff:.2e}; "
          + ("matches the archived table" if same and diff < 1e-9 else "DIFFERS from the archived table"))


if __name__ == "__main__":
    main()
