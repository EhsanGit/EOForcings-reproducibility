#!/usr/bin/env python3
"""
eo_target_volume.py

Volumetric error of the simulated evapotranspiration (ET) against the monthly EO
ET target (MODIS-Terra, monthly totals in mm on the 1 km model grid), for every
experiment and basin, 2007-01 to 2021-12 on the cells where both fields are valid.
Soil moisture is not scored: model and target SM differ in depth and units.

Per experiment and basin:
  pbias_basin        100 (sum_t S_t - sum_t T_t) / sum_t T_t of the basin-mean monthly series
  abs_pbias_cell_median  median over cells of |PBIAS| of the mean monthly ET
  et_sim_mm_yr, et_obs_mm_yr  basin-mean annual ET of model and target
  n_months

Usage (EVE, SLURM array over EXPERIMENTS, then combine):
  python eo_target_volume.py --exp $SLURM_ARRAY_TASK_ID --out <folder>
  python eo_target_volume.py --combine --out <folder>

Author: Ehsan Modiri - UFZ
Date: 2026-11-05
"""

import argparse
import glob
import os

import numpy as np
import pandas as pd
import xarray as xr

from eo_target_skill import EXPERIMENTS, IDS, SIMS, TARGETS, monthly_sim

PERIOD = ("2007-01", "2021-12")


def one(exp, basin):
    t = xr.open_dataset(TARGETS.format(id=IDS[basin], var="et"))["et"].sel(time=slice(*PERIOD))
    t = t.assign_coords(time=t.time.dt.floor("D") - pd.to_timedelta(t.time.dt.day.values - 1, "D"))
    masks = glob.glob(f"{SIMS}/{exp}/mhm_*_mask_{basin}_0p015625deg.nc")
    if not masks:          # basin not run (exp23 Rhine)
        return None
    m = xr.open_dataset(masks[0])["mask"].values > 0
    s = monthly_sim(exp, "et", basin, pd.DatetimeIndex(t.time.values))
    common = np.intersect1d(t.time.values, s.time.values)
    t, s = t.sel(time=common), s.sel(time=common)
    if not (np.allclose(t.lat.values, s.lat.values) and np.allclose(t.lon.values, s.lon.values)):
        s = s.sel(lat=t.lat, lon=t.lon, method="nearest")
    days = pd.DatetimeIndex(common).days_in_month.values[:, None]
    T = t.values.reshape(len(common), -1)[:, m.ravel()].astype(float)            # mm per month
    S = s.values.reshape(len(common), -1)[:, m.ravel()].astype(float) * 86400 * days   # kg m-2 s-1 -> mm per month
    ok = np.isfinite(T) & np.isfinite(S)
    T, S = np.where(ok, T, np.nan), np.where(ok, S, np.nan)
    tb, sb = np.nanmean(T, 1), np.nanmean(S, 1)
    g = np.isfinite(tb) & np.isfinite(sb)
    tc, sc = np.nanmean(T, 0), np.nanmean(S, 0)
    c = np.isfinite(tc) & np.isfinite(sc) & (tc > 0)
    years = len(common) / 12
    return dict(experiment=exp, basin=basin, n_months=len(common),
                pbias_basin=100 * (sb[g].sum() - tb[g].sum()) / tb[g].sum(),
                abs_pbias_cell_median=np.median(np.abs(100 * (sc[c] - tc[c]) / tc[c])),
                et_sim_mm_yr=sb[g].sum() / years, et_obs_mm_yr=tb[g].sum() / years)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp")
    ap.add_argument("--out", required=True)
    ap.add_argument("--combine", action="store_true")
    a = ap.parse_args()
    if a.combine:
        f = f"{a.out}/eo_target_volume_1km.csv"
        if os.path.exists(f):
            raise SystemExit(f"{f} exists")
        d = pd.concat([pd.read_csv(p) for p in sorted(glob.glob(f"{a.out}/eo_volume_parts/*.csv"))])
        d.to_csv(f, index=False)
        print(d.pivot_table(index="experiment", columns="basin", values="pbias_basin").round(1))
        return
    exp = EXPERIMENTS[int(a.exp)] if a.exp.isdigit() else a.exp
    os.makedirs(f"{a.out}/eo_volume_parts", exist_ok=True)
    f = f"{a.out}/eo_volume_parts/{exp}.csv"
    if os.path.exists(f):
        raise SystemExit(f"{f} exists")
    pd.DataFrame([r for r in (one(exp, b) for b in IDS) if r is not None]).to_csv(f, index=False)
    print(f"-> {f}")


if __name__ == "__main__":
    main()
