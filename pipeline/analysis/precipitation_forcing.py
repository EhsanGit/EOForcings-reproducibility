#!/usr/bin/env python3
"""
precipitation_forcing.py

Precipitation of the two forcings over 2007-2022, as read by mHM, on the 1 km
model mask of each basin:
  EO          CNR-IRPI merged ERA5-IMERG-SM2RAIN-ASCAT precipitation (roundrobin/<id>/pre.nc;
              HYPER-P in Po and Rhine), read by exp30, exp40 and x1-x4
  EMO/CHIRPS  EMO-1 (Po, Rhine; meteo_emo_tier2/meteo_1990_2022_v2) and CHIRPS (Tugela;
              meteo_chirps/meteo_1988_2022), read by exp10, exp21 and x5-x8
Each field is taken to the 1 km grid by nearest neighbour and averaged over the
basin mask.

Outputs (--out, new folder; not replaced unless --overwrite):
  precip_basin_annual.csv      basin, forcing, year, p_mm (basin-mean annual total)
  precip_basin_monthly.csv     basin, forcing, month, p_mm (mean monthly total, 2007-2022)
  precip_mean_annual_1km.npz   <basin>_eo, <basin>_conv (mm/yr on the 1 km grid, NaN outside)

Usage (EVE, about 1 h, 32 GB):
  /global/apps/modiri/conda_envs/4dhydro_wp5_env/bin/python precipitation_forcing.py --out <folder>

Author: Ehsan Modiri - UFZ
Date: 2026-10-21
"""

import argparse
import os

import numpy as np
import pandas as pd
import xarray as xr

IDS = {"po": "6348800", "rhine": "6435060", "tugela": "1160880"}
EO = "/data/4dhydro/data/processed/roundrobin/{id}/pre.nc"
CONV = {"po": "/data/4dhydro/mhm_input/v3_basins_4dhydro/6348800/meteo_emo_tier2/meteo_1990_2022_v2/pre.nc",
        "rhine": "/data/4dhydro/mhm_input/v3_basins_4dhydro/6435060/meteo_emo_tier2/meteo_1990_2022_v2/pre.nc",
        "tugela": "/data/4dhydro/mhm_input/v3_basins_4dhydro/1160880/meteo_chirps/meteo_1988_2022/pre.nc"}
YEARS = range(2007, 2023)


def to_grid(field, lat, lon):
    f = field.sortby("lat").sortby("lon")
    return f.sel(lat=xr.DataArray(lat, dims="lat"), lon=xr.DataArray(lon, dims="lon"), method="nearest").values


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--masks", required=True, help="basin_masks_1km.npz of export_geometry.py")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    files = [f"{a.out}/precip_basin_annual.csv", f"{a.out}/precip_basin_monthly.csv",
             f"{a.out}/precip_mean_annual_1km.npz"]
    if any(os.path.exists(f) for f in files) and not a.overwrite:
        raise SystemExit(f"output exists in {a.out}")
    geo = np.load(a.masks)
    annual, monthly, maps = [], [], {}
    for basin, bid in IDS.items():
        lat, lon, mask = geo[f"{basin}_lat"], geo[f"{basin}_lon"], geo[f"{basin}_mask"] > 0
        for forcing, path in (("EO", EO.format(id=bid)), ("EMO/CHIRPS", CONV[basin])):
            ds = xr.open_dataset(path)
            p = ds["pre"]
            total = np.zeros(mask.shape)
            mon = np.zeros(12)
            for y in YEARS:
                py = p.sel(time=str(y))
                ms = py.resample(time="MS").sum("time", min_count=1).load()
                grid = np.stack([to_grid(ms.isel(time=k), lat, lon) for k in range(ms.sizes["time"])])
                yr = grid.sum(0)
                total += yr
                annual.append(dict(basin=basin, forcing=forcing, year=y, p_mm=float(np.nanmean(yr[mask]))))
                mon[ms.time.dt.month.values - 1] += [np.nanmean(g[mask]) for g in grid]
                print(basin, forcing, y, round(annual[-1]["p_mm"], 1), flush=True)
            mean = np.where(mask, total / len(YEARS), np.nan)
            maps[f"{basin}_{'eo' if forcing == 'EO' else 'conv'}"] = mean.astype(np.float32)
            for k in range(12):
                monthly.append(dict(basin=basin, forcing=forcing, month=k + 1, p_mm=mon[k] / len(YEARS)))
    os.makedirs(a.out, exist_ok=True)
    pd.DataFrame(annual).to_csv(files[0], index=False)
    pd.DataFrame(monthly).to_csv(files[1], index=False)
    np.savez_compressed(files[2], **maps)
    s = pd.DataFrame(annual).groupby(["basin", "forcing"]).p_mm.mean().unstack()
    print(s.round(0).to_string())
    print("\n".join(f"-> {f}" for f in files))


if __name__ == "__main__":
    main()
