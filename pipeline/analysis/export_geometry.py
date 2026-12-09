#!/usr/bin/env python3
"""
export_geometry.py

Geometry for the maps of the EO forcings study: the 1 km (0.015625 deg) model
mask of each basin and the coordinates of every evaluated gauge.

Inputs:  <saves>/observations/<exp>/q/<basin>/meta.parquet   (gauge id, lat, lon, area, mean flow)
         /data/4dhydro/data/processed/eo_forcings/simulations/mhm/exp30/mhm_*_mask_<basin>_0p015625deg.nc
Outputs (--out, new folder; not replaced unless --overwrite):
  gauge_coordinates.csv   basin, station, name, lat, lon, area, average
  basin_masks_1km.npz     <basin>_lat, <basin>_lon, <basin>_mask

Usage (EVE):
  export LD_LIBRARY_PATH=/global/apps/modiri/conda_envs/4dhydro_wp5_env/lib
  /global/apps/modiri/conda_envs/4dhydro_wp5_env/bin/python export_geometry.py --out <folder>

Author: Ehsan Modiri - UFZ
Date: 2026-10-21
"""

import argparse
import glob
import os

import numpy as np
import pandas as pd
import xarray as xr

STUDY = "/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings"
SIMS = "/data/4dhydro/data/processed/eo_forcings/simulations/mhm"
BASINS = ["po", "rhine", "tugela"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    fg, fm = f"{a.out}/gauge_coordinates.csv", f"{a.out}/basin_masks_1km.npz"
    if (os.path.exists(fg) or os.path.exists(fm)) and not a.overwrite:
        raise SystemExit(f"output exists in {a.out}")

    rows = []
    for basin in BASINS:
        for f in sorted(glob.glob(f"{STUDY}/observations/exp*/q/{basin}/meta.parquet")):
            m = pd.read_parquet(f)
            rows.append(m.reset_index().rename(columns={"index": "station", "id": "name"})
                        [["station", "name", "lat", "lon", "area", "average"]].assign(basin=basin))
    g = pd.concat(rows).drop_duplicates(["basin", "station"]).sort_values(["basin", "station"])
    g[["basin", "station", "name", "lat", "lon", "area", "average"]].to_csv(fg, index=False)
    print(f"-> {fg} ({len(g)} gauges)")

    out = {}
    for basin in BASINS:
        f = glob.glob(f"{SIMS}/exp30/mhm_*_mask_{basin}_0p015625deg.nc")[0]
        d = xr.open_dataset(f)
        out[f"{basin}_lat"], out[f"{basin}_lon"] = d.lat.values, d.lon.values
        out[f"{basin}_mask"] = (d["mask"].values > 0).astype(np.int8)
    np.savez_compressed(fm, **out)
    print(f"-> {fm}")


if __name__ == "__main__":
    main()
