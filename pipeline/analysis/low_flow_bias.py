#!/usr/bin/env python3
"""
low_flow_bias.py

Linear low- and high-flow diagnostics of daily discharge for every experiment,
basin and gauge (mHM, about 1 km, 2007-2022), complementing flow_regime_skill.py,
whose log-space FLV (Yilmaz et al., 2008) is hard to read where flows fall to zero
(Tugela). Same saved series and daily aggregation as kge_analysis.py.

Per gauge:
  blv     bias of the low-flow volume, flows with exceedance probability >= 0.7
          (bottom 30 % of the flow duration curve), linear: 100 (sum Qs - sum Qo) / sum Qo
  q95     ratio of the simulated to the observed flow exceeded 95 % of the time
  q05     ratio of the simulated to the observed flow exceeded 5 % of the time
  bjja, bdjf  seasonal volume bias (%), JJA and DJF

Inputs:  as flow_regime_skill.py
Outputs: <out>/low_flow_gauges_1km.csv (not replaced unless --overwrite)

Usage (EVE):
  python low_flow_bias.py --out <folder> --workers 8

Author: Ehsan Modiri - UFZ
Date: 2026-10-21
"""

import argparse
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd

from _qcal import source

from flow_regime_skill import GAUGES, STUDY

RES = "0p015625deg"
START, END = pd.Timestamp("2007-01-01"), pd.Timestamp("2022-12-31")


def one(args):
    exp, basin, i = args
    fo = f"{STUDY}/observations/{source(exp, basin)}/q/{basin}/data/discharge_{i}.parquet"
    fs = f"{STUDY}/simulations/mhm/q/{source(exp, basin)}/{basin}/{RES}/data/discharge_{i}.parquet"
    if not (os.path.isfile(fo) and os.path.isfile(fs)):
        return None
    d = pd.merge(pd.read_parquet(fo), pd.read_parquet(fs), on="date").rename(
        columns={"discharge_x": "o", "discharge_y": "s"})
    d = d[(d.date >= START) & (d.date <= END)]
    d = d.groupby(d.date.dt.normalize()).agg({"o": "mean", "s": "mean"}).reset_index().dropna()
    if len(d) < 730:
        return None
    o, s = np.sort(d.o.to_numpy())[::-1], np.sort(d.s.to_numpy())[::-1]
    n = len(o)
    p = (np.arange(1, n + 1) - 0.5) / n
    low = p >= 0.7
    blv = 100 * (s[low].sum() - o[low].sum()) / o[low].sum() if o[low].sum() > 0 else np.nan
    q = lambda x, pp: np.interp(pp, p, x)
    q95 = q(s, 0.95) / q(o, 0.95) if q(o, 0.95) > 0 else np.nan
    q05 = q(s, 0.05) / q(o, 0.05) if q(o, 0.05) > 0 else np.nan
    m = d.date.dt.month
    vb = lambda sel: 100 * (d.s[sel].sum() - d.o[sel].sum()) / d.o[sel].sum() if d.o[sel].sum() > 0 else np.nan
    return dict(experiment=exp, basin=basin, station=i, blv=blv, q95=q95, q05=q05,
                bjja=vb(m.isin((6, 7, 8))), bdjf=vb(m.isin((12, 1, 2))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gauges", default=GAUGES)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    path = f"{a.out}/low_flow_gauges_1km.csv"
    if os.path.exists(path) and not a.overwrite:
        raise SystemExit(f"{path} exists")
    g = pd.read_csv(a.gauges)
    jobs = list(g[["experiment", "basin", "station"]].itertuples(index=False, name=None))
    with Pool(a.workers) as pool:
        rows = [r for r in pool.map(one, jobs, chunksize=20) if r is not None]
    d = pd.DataFrame(rows)
    d.to_csv(path, index=False)
    print(d.drop(columns="station").groupby(["basin", "experiment"]).median().round(2).to_string())
    print(f"-> {path}")


if __name__ == "__main__":
    main()
