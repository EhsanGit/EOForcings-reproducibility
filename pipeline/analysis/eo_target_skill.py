#!/usr/bin/env python3
"""
eo_target_skill.py

Agreement of simulated soil moisture (SM) and evapotranspiration (ET) with the
EO calibration targets, for every experiment and basin at about 1 km. The targets
are the monthly round-robin fields read by the calibrations
(/data/4dhydro/data/processed/roundrobin/<id>/sm.nc, et.nc, on the 1 km model grid).

Simulated daily fields (delivery files linked in eo_forcings/simulations/mhm/<exp>/)
are averaged to calendar months and compared month by month over
  SM  2016-01 to 2022-09 (all target months; the SM calibration period)
  ET  2007-01 to 2021-12 (target months inside the forward runs; ET calibration 2009-2021)
on the cells where both fields are finite and inside the model mask.

Per experiment, basin and variable:
  spaef_median, spaef_mean   SPAEF (Koch et al., 2018) of each monthly map: 1 - sqrt((r-1)^2 +
                             (cv ratio-1)^2 + (histogram overlap-1)^2), z-scores, 100 bins
  spaef_r, spaef_cv, spaef_hist  medians of the three components
  r_basin                    correlation of the basin-mean monthly series
  r_cell_median              median over cells of the temporal correlation of monthly values
  r_anom_cell_median         as r_cell_median, after removing each cell's mean seasonal cycle
  n_months
Bias is not scored: model SM (volumetric, %) and target SM (m3 m-3) differ in depth and
porosity, and both objectives are insensitive to the mean.

Usage (EVE, one experiment per call or a SLURM array over EXPERIMENTS):
  python eo_target_skill.py --exp exp51 --out <folder>/eo_target_parts
  python eo_target_skill.py --combine --out <folder>      (after all parts)

Author: Ehsan Modiri - UFZ
Date: 2026-10-21
"""

import argparse
import glob
import os

import numpy as np
import pandas as pd
import xarray as xr

SIMS = "/data/4dhydro/data/processed/eo_forcings/simulations/mhm"
TARGETS = "/data/4dhydro/data/processed/roundrobin/{id}/{var}.nc"
IDS = {"po": "6348800", "rhine": "6435060", "tugela": "1160880"}
PERIOD = {"sm": ("2016-01", "2022-09"), "et": ("2007-01", "2021-12")}
EXPERIMENTS = ["exp10", "exp21", "exp30", "exp40", "exp23", "exp27"] + [f"exp{d}{k}" for d in (3, 4, 5, 6) for k in (1, 2, 4, 5, 6, 8)]


def spaef(o, s, bins=100):
    if o.size < 10 or np.std(o) == 0 or np.std(s) == 0:
        return np.nan, np.nan, np.nan, np.nan
    r = np.corrcoef(o, s)[0, 1]
    cv = (np.std(s) / np.mean(s)) / (np.std(o) / np.mean(o))
    zo, zs = (o - o.mean()) / o.std(), (s - s.mean()) / s.std()
    lo, hi = min(zo.min(), zs.min()), max(zo.max(), zs.max())
    ho, _ = np.histogram(zo, bins=bins, range=(lo, hi))
    hs, _ = np.histogram(zs, bins=bins, range=(lo, hi))
    h = np.minimum(ho, hs).sum() / ho.sum()
    return 1 - np.sqrt((r - 1) ** 2 + (cv - 1) ** 2 + (h - 1) ** 2), r, cv, h


def cell_corr(a, b):
    """Temporal correlation per cell of (time, cell) arrays with NaNs."""
    ok = np.isfinite(a) & np.isfinite(b)
    n = ok.sum(0)
    a = np.where(ok, a, np.nan); b = np.where(ok, b, np.nan)
    am, bm = np.nanmean(a, 0), np.nanmean(b, 0)
    cov = np.nansum((a - am) * (b - bm), 0)
    den = np.sqrt(np.nansum((a - am) ** 2, 0) * np.nansum((b - bm) ** 2, 0))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = cov / den
    r[(n < 24) | (den == 0)] = np.nan
    return r


def monthly_sim(exp, var, basin, months):
    years = sorted({m.year for m in months})
    out = []
    for y in years:
        f = glob.glob(f"{SIMS}/{exp}/mhm_*_{var}_{basin}_0p015625deg_daily_{exp}_{y}0101_{y}1231.nc")
        if not f:
            continue
        x = xr.open_dataset(f[0])[var]
        if "depth" in x.dims:
            x = x.isel(depth=0)
        x = x.assign_coords(time=x.time.dt.floor("D"))
        out.append(x.resample(time="MS").mean().load())
    if not out:
        return None
    return xr.concat(out, "time")


def one(exp, basin, var):
    bid = IDS[basin]
    t = xr.open_dataset(TARGETS.format(id=bid, var=var))[var]
    t = t.sel(time=slice(*PERIOD[var]))
    t = t.assign_coords(time=t.time.dt.floor("D") - pd.to_timedelta(t.time.dt.day.values - 1, "D"))
    masks = glob.glob(f"{SIMS}/{exp}/mhm_*_mask_{basin}_0p015625deg.nc")
    if not masks:          # basin not run (exp23 Rhine)
        return None
    m = xr.open_dataset(masks[0])["mask"].values > 0
    s = monthly_sim(exp, var, basin, pd.DatetimeIndex(t.time.values))
    if s is None:
        return None
    common = np.intersect1d(t.time.values, s.time.values)
    t, s = t.sel(time=common), s.sel(time=common)
    if not (np.allclose(t.lat.values, s.lat.values) and np.allclose(t.lon.values, s.lon.values)):
        s = s.sel(lat=t.lat, lon=t.lon, method="nearest")
    T = t.values.reshape(len(common), -1)[:, m.ravel()]
    S = s.values.reshape(len(common), -1)[:, m.ravel()]
    sp = []
    for k in range(len(common)):
        ok = np.isfinite(T[k]) & np.isfinite(S[k])
        sp.append(spaef(T[k][ok].astype(float), S[k][ok].astype(float)))
    sp = np.array(sp)
    both = np.isfinite(T) & np.isfinite(S)
    tb = np.array([T[k][both[k]].mean() if both[k].any() else np.nan for k in range(len(common))])
    sb = np.array([S[k][both[k]].mean() if both[k].any() else np.nan for k in range(len(common))])
    ok = np.isfinite(tb) & np.isfinite(sb)
    mon = pd.DatetimeIndex(common).month.values
    Ta, Sa = T.copy(), S.copy()
    for mm in np.unique(mon):
        i = mon == mm
        Ta[i] -= np.nanmean(T[i], 0); Sa[i] -= np.nanmean(S[i], 0)
    return dict(experiment=exp, basin=basin, variable=var, n_months=len(common),
                first=str(common[0])[:7], last=str(common[-1])[:7],
                spaef_median=np.nanmedian(sp[:, 0]), spaef_mean=np.nanmean(sp[:, 0]),
                spaef_r=np.nanmedian(sp[:, 1]), spaef_cv=np.nanmedian(sp[:, 2]), spaef_hist=np.nanmedian(sp[:, 3]),
                r_basin=np.corrcoef(tb[ok], sb[ok])[0, 1],
                r_cell_median=np.nanmedian(cell_corr(T, S)),
                r_anom_cell_median=np.nanmedian(cell_corr(Ta, Sa)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", help="experiment, or index into EXPERIMENTS (SLURM_ARRAY_TASK_ID)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--combine", action="store_true")
    a = ap.parse_args()
    if a.combine:
        f = f"{a.out}/eo_target_skill_1km.csv"
        if os.path.exists(f):
            raise SystemExit(f"{f} exists")
        d = pd.concat([pd.read_csv(p) for p in sorted(glob.glob(f"{a.out}/eo_target_parts/*.csv"))])
        d.to_csv(f, index=False)
        print(d.pivot_table(index="experiment", columns=["variable", "basin"], values="spaef_median").round(3))
        print(f"-> {f}")
        return
    exp = EXPERIMENTS[int(a.exp)] if a.exp.isdigit() else a.exp
    os.makedirs(a.out, exist_ok=True)
    f = f"{a.out}/{exp}.csv"
    if os.path.exists(f):
        raise SystemExit(f"{f} exists")
    rows = []
    for basin in IDS:
        for var in ("sm", "et"):
            r = one(exp, basin, var)
            if r is not None:
                rows.append(r)
                print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    pd.DataFrame(rows).to_csv(f, index=False)
    print(f"-> {f}")


if __name__ == "__main__":
    main()
