#!/usr/bin/env python3
"""
flow_regime_skill.py

Seasonal and flow-regime skill of daily discharge for every experiment, basin
and gauge of the EO forcings study (mHM, about 1 km, window 2007-2022), from the
observed and simulated series saved by the benchmarking (same series and same
daily aggregation as kge_analysis.py).

Per gauge:
  kge, kge_r, kge_alpha, kge_beta     all days of the window (check against
                                      kge_gauges_window_1km.csv)
  kge_<s>, r_<s>, alpha_<s>, beta_<s> the same for each season s = djf, mam, jja, son
                                      (days of that season in all years, at least 180 days)
  fhv   bias of the high-flow segment of the flow duration curve, top 2 % (%)
  fms   bias of the slope of the mid-segment, exceedance 0.2-0.7, in log space (%)
  flv   bias of the low-flow segment, exceedance 0.7-1.0, in log space (%)
        (Yilmaz et al., 2008; flows below 1e-3 x mean observed flow set to that value
        before taking logs, so that zero flows in the Tugela do not break the measure)
  rb_obs, rb_sim  Richards-Baker flashiness index (Baker et al., 2004), consecutive days only
  q_obs, q_sim    mean daily discharge (m3 s-1) over the common days

Inputs:  <saves>/analysis_exp40_restored_20261021/kge_gauges_window_1km.csv (gauge list)
         <saves>/observations/<exp>/q/<basin>/data/discharge_<gauge>.parquet
         <saves>/simulations/mhm/q/<exp>/<basin>/<res>/data/discharge_<gauge>.parquet
Outputs (--out, new folder; files are not replaced unless --overwrite):
  flow_regime_gauges_1km.csv    one row per experiment, basin and gauge
  flow_regime_median_1km.csv    medians per experiment and basin

Usage (EVE):
  export LD_LIBRARY_PATH=/global/apps/modiri/conda_envs/4dhydro_wp5_env/lib
  /global/apps/modiri/conda_envs/4dhydro_wp5_env/bin/python flow_regime_skill.py \
      --out /data/4dhydro/data/processed/eo_forcings/saves_eo_forcings/analysis_process_20261021

Author: Ehsan Modiri - UFZ
Date: 2026-10-21
"""

import argparse
import os

import numpy as np
import pandas as pd

from _qcal import source

STUDY = "/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings"
GAUGES = f"{STUDY}/analysis_exp40_restored_20261021/kge_gauges_window_1km.csv"
SEASONS = {"djf": (12, 1, 2), "mam": (3, 4, 5), "jja": (6, 7, 8), "son": (9, 10, 11)}
MIN_SEASON_DAYS = 180


def kge_parts(o, s):
    """KGE (Gupta et al., 2009) and r, alpha (std ratio), beta (mean ratio)."""
    if len(o) < 2 or np.std(o) == 0 or np.mean(o) == 0 or np.std(s) == 0:
        return dict(kge=np.nan, r=np.nan, alpha=np.nan, beta=np.nan)
    r = np.corrcoef(o, s)[0, 1]
    a = np.std(s) / np.std(o)
    b = np.mean(s) / np.mean(o)
    return dict(kge=1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2), r=r, alpha=a, beta=b)


def fdc_signatures(o, s):
    """FHV, FMS, FLV of Yilmaz et al. (2008), in %."""
    eps = 1e-3 * np.mean(o)
    os_, ss = np.sort(o)[::-1], np.sort(s)[::-1]     # descending: exceedance increases
    n = len(os_)
    p = (np.arange(1, n + 1) - 0.5) / n
    h = p <= 0.02
    fhv = 100 * (ss[h] - os_[h]).sum() / os_[h].sum() if os_[h].sum() > 0 else np.nan
    lo, ls = np.log(np.maximum(os_, eps)), np.log(np.maximum(ss, eps))
    q = lambda x, pp: np.interp(pp, p, x)
    so = q(lo, 0.2) - q(lo, 0.7)
    fms = 100 * ((q(ls, 0.2) - q(ls, 0.7)) - so) / so if so != 0 else np.nan
    low = p >= 0.7
    to = (lo[low] - lo[low].min()).sum()
    ts = (ls[low] - ls[low].min()).sum()
    flv = -100 * (ts - to) / to if to != 0 else np.nan
    return dict(fhv=fhv, fms=fms, flv=flv)


def flashiness(d, col):
    """Richards-Baker index over pairs of consecutive days."""
    dd = d.date.diff().dt.days == 1
    num = d[col].diff().abs()[dd].sum()
    den = d[col][dd].sum()
    return num / den if den > 0 else np.nan


def gauge_scores(fo, fs, start, end):
    obs, sim = pd.read_parquet(fo), pd.read_parquet(fs)
    d = pd.merge(obs, sim, on="date").rename(columns={"discharge_x": "o", "discharge_y": "s"})
    d = d[(d.date >= start) & (d.date <= end)]
    d = d.groupby(d.date.dt.normalize()).agg({"o": "mean", "s": "mean"}).reset_index()
    d = d.dropna()
    if len(d) < 730:
        return None
    o, s = d.o.to_numpy(float), d.s.to_numpy(float)
    k = kge_parts(o, s)
    row = dict(kge=k["kge"], kge_r=k["r"], kge_alpha=k["alpha"], kge_beta=k["beta"])
    m = d.date.dt.month
    for name, months in SEASONS.items():
        sel = m.isin(months).to_numpy()
        ks = kge_parts(o[sel], s[sel]) if sel.sum() >= MIN_SEASON_DAYS else kge_parts([], [])
        row.update({f"kge_{name}": ks["kge"], f"r_{name}": ks["r"], f"alpha_{name}": ks["alpha"],
                    f"beta_{name}": ks["beta"]})
    row.update(fdc_signatures(o, s))
    row.update(rb_obs=flashiness(d, "o"), rb_sim=flashiness(d, "s"), q_obs=o.mean(), q_sim=s.mean(),
               n_days=len(d))
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--gauges", default=GAUGES)
    ap.add_argument("--resolution", default="0p015625deg")
    ap.add_argument("--window", default="2007-01-01,2022-12-31")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    paths = [f"{a.out}/flow_regime_gauges_1km.csv", f"{a.out}/flow_regime_median_1km.csv"]
    if any(os.path.exists(p) for p in paths) and not a.overwrite:
        raise SystemExit(f"output exists in {a.out}; use --overwrite or another --out")
    start, end = (pd.Timestamp(x) for x in a.window.split(","))

    g = pd.read_csv(a.gauges)
    rows = []
    for (exp, basin), gg in g.groupby(["experiment", "basin"]):
        for i in gg.station:
            fo = f"{STUDY}/observations/{source(exp, basin)}/q/{basin}/data/discharge_{i}.parquet"
            fs = f"{STUDY}/simulations/mhm/q/{source(exp, basin)}/{basin}/{a.resolution}/data/discharge_{i}.parquet"
            if not (os.path.isfile(fo) and os.path.isfile(fs)):
                print(f"{exp} {basin} {i}: series missing")
                continue
            r = gauge_scores(fo, fs, start, end)
            if r is not None:
                rows.append(dict(experiment=exp, basin=basin, station=i, **r))
        print(f"{exp} {basin}: {len(gg)} gauges", flush=True)
    d = pd.DataFrame(rows)
    chk = d.merge(g[["experiment", "basin", "station", "kge"]], on=["experiment", "basin", "station"],
                  suffixes=("", "_table"))
    print(f"max |KGE - table KGE| = {np.nanmax(np.abs(chk.kge - chk.kge_table)):.2e}")
    d.to_csv(paths[0], index=False)
    med = d.drop(columns="station").groupby(["experiment", "basin"]).median()
    med.insert(0, "n_gauges", d.groupby(["experiment", "basin"]).size())
    med.reset_index().to_csv(paths[1], index=False)
    print("\n".join(f"-> {p}" for p in paths))


if __name__ == "__main__":
    main()
