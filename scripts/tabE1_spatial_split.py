"""Table E1 (tab:spatial): where four key comparisons gain or lose discharge skill. For
the four contrasts of the maps in Fig. E3 (Default: H - E, Q-cal: H - E,
SPAEF-SM (H) - Default (H), PD-SM+ET+Q (E) - Q-cal (E)) and every basin, the gauge-wise
dKGE is split by region and by size:
  region  Po: Alpine and pre-Alpine gauges north of 45.4 N against the rest
          (Apennines and plain); Rhine: Alpine Rhine and Swiss gauges south of
          47.8 N against the rest; Tugela: escarpment gauges west of 29.6 E
          against the rest
  size    gauges with a mean observed flow above the basin median ("large")
          against the others; Spearman correlation of dKGE with log mean flow
Simple geographic splits, used to describe the maps, not as a regionalisation.

Inputs:  data/basins/kge_gauges_window_1km.csv, gauge_coordinates.csv
Outputs: output/tables/tabE1_spatial_split.csv (also printed in the layout of Table E1)

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-12-09)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from eofo.common import run_label
from eofo.paths import TABLE_DIR, data_file

CONTRASTS = [("exp30", "exp10"), ("qcalH", "qcalE"), ("exp31", "exp30"), ("exp68", "qcalE")]
SPLIT = {"po": ("lat", 45.4, "Alpine (N of 45.4 N)"), "rhine": ("lat", 47.8, "Alpine (S of 47.8 N)"),
         "tugela": ("lon", 29.6, "escarpment (W of 29.6 E)")}


def main():
    path = TABLE_DIR / "tabE1_spatial_split.csv"
    g = pd.read_csv(data_file("basins", "kge_gauges_window_1km.csv"))
    xy = pd.read_csv(data_file("basins", "gauge_coordinates.csv")).set_index(["basin", "station"])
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
    print("\nIn the layout of Table E1 (mountain part, rest, large rivers, small rivers, rho):")
    for (ea, eb), t in out.groupby(["experiment", "reference"], sort=False):
        for _, r in t.iterrows():
            print(f"{run_label(ea):>18s} - {run_label(eb):<12s} {r.basin:7s}" + "".join(
                f"{v:+7.2f}" for v in (r.median_region, r.median_rest, r.median_large, r.median_small, r.spearman_logq)))
    print(f"-> {path}")


if __name__ == "__main__":
    main()
