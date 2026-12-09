#!/usr/bin/env python3
"""
catchment_drivers.py: climate and terrain of each SCC gauge zone (own area between a gauge and the
gauges upstream; L0_gaugeCatchment of the network restart), 2008-2022:
elevation (L0 dem), precipitation of EMO-1 and HYPER-P, snowfall fraction (P on days with EMO-1
tavg < 0 C), mean temperature, PET (EMO-1 Hargreaves-Samani). Sums per zone are written to
catchment_drivers_zones.npz; upstream totals per gauge are built in the analysis script.
L0 1/512 deg and meteo 1/64 deg share the north-west corner (-11 E, 71.25 N): meteo = L0 // 8.
Usage (datascience3, nohup): python catchment_drivers.py [d0 d1 tag]
Author: Ehsan Modiri - UFZ, 2026-11-22
"""
import sys
import time
import numpy as np
import netCDF4 as nc
import pandas as pd
import scipy.sparse as sp
from multiprocessing import Process

R = "/data/4dhydro/mhm_output/europe_2x2/v2_fao_euhicam"
NET = f"{R}/network_ds3/restart/mRM_restart_network.nc"
S = "/data/4dhydro/data/processed/europe_2x2/setup_common_fao_euhicam_v2"
MET = "/data/4dhydro/data/processed/europe_2x2/meteo_1km_common"
OUT = f"{R}/analysis_full/drivers"
NR0, NC0, NRM, NCM, NG = 19584, 27136, 2448, 3392, 2619
# period as day indices from 2007-01-01; default 2008-2022, second pass "0 365 _2007" adds 2007
D0, D1 = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (365, 5844)
TAG = sys.argv[3] if len(sys.argv) > 3 else ""


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def build_w():
    """zones x meteo cells, weight = number of L0 cells x cos(lat) (relative area)."""
    lab = nc.Dataset(NET)["L0_gaugeCatchment"]
    gi = pd.read_csv(f"{S}/gauges_master/gauges.csv").set_index("grdc_no")
    ids = [int(l.split("=")[1]) for l in open(f"{S}/gauges_master/evaluation_gauges.nml") if l.strip().startswith("gauge_id")]
    assert len(ids) == NG
    ok = 0
    for k, g in enumerate(ids[:200]):
        r, c = int(gi.at[g, "row"]), int(gi.at[g, "col"])
        ok += int(lab[r, c] == k + 1)
    log(f"orientation check: gauge cell carries own label for {ok}/200 gauges")
    rows, cols, vals = [], [], []
    lat0 = 71.25 - (np.arange(NR0) + 0.5) / 512
    for mr in range(NRM):
        b = np.ma.filled(lab[mr * 8:(mr + 1) * 8, :], -1)
        w = np.cos(np.deg2rad(lat0[mr * 8:(mr + 1) * 8]))[:, None] * np.ones((1, NC0))
        m = b > 0
        key = b[m].astype(np.int64) * NCM + (np.nonzero(m)[1] // 8)
        u, inv = np.unique(key, return_inverse=True)
        s = np.bincount(inv, weights=w[m])
        rows.append(u // NCM - 1); cols.append(mr * NCM + u % NCM); vals.append(s)
    W = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(NG, NRM * NCM))
    sp.save_npz(f"{OUT}/W.npz", W)
    np.save(f"{OUT}/gauge_ids.npy", np.array(ids))
    log("W built", W.nnz)


def met_job(name, var_files):
    W = sp.load_npz(f"{OUT}/W.npz")
    ds = {k: nc.Dataset(f) for k, f in var_files.items()}
    acc = {}
    for i in range(D0, D1):
        x = {k: np.ma.filled(d.variables[k.split("_")[0]][i].astype("f8"), np.nan).ravel() for k, d in ds.items()}
        valid = {k: np.isfinite(v) for k, v in x.items()}
        for k in x:
            v = np.where(valid[k], x[k], 0.0)
            acc[k] = acc.get(k, 0) + W @ v
            acc[k + "_w"] = acc.get(k + "_w", 0) + W @ valid[k].astype("f8")
        if "tavg" in x:
            cold = valid["tavg"] & (x["tavg"] < 0.0)
            for k in x:
                if k.startswith("pre"):
                    acc[k + "_snow"] = acc.get(k + "_snow", 0) + W @ np.where(valid[k] & cold, x[k], 0.0)
        if (i - D0) % 365 == 0:
            log(name, "day", i)
    np.savez(f"{OUT}/{name}{TAG}.npz", **acc)
    log(name, "done")


def dem_job():
    lab = nc.Dataset(NET)["L0_gaugeCatchment"]
    lat0 = 71.25 - (np.arange(NR0) + 0.5) / 512
    s = np.zeros(NG + 1); s2 = np.zeros(NG + 1); w = np.zeros(NG + 1); hi = np.zeros(NG + 1)
    reader = pd.read_csv(f"{S}/morph/dem.asc", skiprows=6, header=None, sep=r"\s+", dtype=np.float32, chunksize=512)
    r0 = 0
    for blk in reader:
        z = blk.values
        n = z.shape[0]
        b = np.ma.filled(lab[r0:r0 + n, :], -1)
        cw = np.cos(np.deg2rad(lat0[r0:r0 + n]))[:, None] * np.ones((1, NC0))
        m = (b > 0) & (z > -9000)
        s += np.bincount(b[m], weights=cw[m] * z[m], minlength=NG + 1)
        s2 += np.bincount(b[m], weights=cw[m] * z[m] ** 2, minlength=NG + 1)
        hi += np.bincount(b[m], weights=cw[m] * (z[m] > 1000), minlength=NG + 1)
        w += np.bincount(b[m], weights=cw[m], minlength=NG + 1)
        r0 += n
        log("dem rows", r0)
    np.savez(f"{OUT}/dem.npz", s=s[1:], s2=s2[1:], hi=hi[1:], w=w[1:])
    log("dem done")


if __name__ == "__main__":
    import os
    os.makedirs(OUT, exist_ok=True)
    if not os.path.exists(f"{OUT}/W.npz"):
        build_w()
    jobs = [Process(target=met_job, args=("pre_tavg", {"pre_E": f"{MET}/emo/pre.nc", "pre_H": f"{MET}/hyperp_filled/pre.nc",
                                                        "tavg": f"{MET}/emo/tavg.nc"})),
            Process(target=met_job, args=("pet", {"pet": f"{MET}/emo/pet.nc"})),
            ] + ([] if os.path.exists(f"{OUT}/dem.npz") else [Process(target=dem_job)])
    for j in jobs:
        j.start()
    for j in jobs:
        j.join()
    log("all done")
