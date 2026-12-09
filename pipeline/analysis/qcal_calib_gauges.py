#!/usr/bin/env python3
"""
qcal_calib_gauges.py: calibration results of the discharge-only runs (Table S1 of the
Supplement: is Q-cal good where it was calibrated?). For each Q-cal run and basin, daily KGE (paper code:
hydroeval, >= 730 days) at the calibration gauges inside the calibration period and in 2007-2022,
and at the other gauges in 2007-2022. Runs evaluated at 1 km (0p015625deg) as in the paper.

  1 km, 2016-01..2021-12: exp23 (HYPER-P), exp27 (EMO-1/CHIRPS)      -> Q-cal of the manuscript
  0.0625 deg, longer periods: exp40 (HYPER-P, 2012-2022), exp21 (EMO-1/CHIRPS, parameters of exp20)
  exp30 / exp10 (Default) at the same gauges for comparison.

Output: saves_eo_forcings/qcal_calib_gauges_20261204/{qcal_calib_gauges.csv, gauge_kge.csv}
Author: Ehsan Modiri - UFZ, 2026-12-04
"""
import datetime as dt
import glob
import os
import re
import warnings

import hydroeval as he
import pandas as pd

S = "/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings"
T = "/data/4dhydro/mhm_output/tier2"
OUT = f"{S}/qcal_calib_gauges_20261204"
RES = "0p015625deg"
BASINS = {"po": "6348800", "rhine": "6435060", "tugela": "1160880"}
# run: (forcing, calibration id for the gauge list, calibration period)
RUNS = {"exp23": ("H", "exp23", ("2016-01-01", "2021-12-31")),
        "exp27": ("E", "exp27", ("2016-01-01", "2021-12-31")),
        "exp40": ("H", "exp40", ("2012-01-01", "2022-12-31")),
        "exp21": ("E", "exp20", ("2005-01-01", "2022-12-31")),
        "exp30": ("H", None, None), "exp10": ("E", None, None)}
FULL = ("2007-01-01", "2022-12-31")


def kge(obs, sim, d0, d1):
    d = pd.merge(obs, sim, on="date").rename(columns={"discharge_x": "observed", "discharge_y": "simulated"})
    d = d[(d.date >= pd.Timestamp(d0)) & (d.date <= pd.Timestamp(d1))].dropna()
    if d.index.size < 730:
        return None
    d["agg"] = [dt.datetime.strftime(x, "%Y%m%d") for x in d["date"]]
    d = d.groupby("agg").aggregate({"date": "min", "observed": "mean", "simulated": "mean"})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return he.evaluator(he.kge, d["simulated"], d["observed"])[0][0]


def calib_gauges(cid, b):
    fs = sorted(glob.glob(f"{T}/{cid}/{b}/opt/exe_run0*_*/mhm.nml"))
    if not fs:
        return None
    return {g.strip() for g in re.findall(r"(?m)^\s*Gauge_id\(1,\d+\)\s*=\s*(\S+)", open(fs[0]).read())}


os.makedirs(OUT, exist_ok=True)
if os.path.exists(f"{OUT}/qcal_calib_gauges.csv"):
    raise SystemExit(f"{OUT}/qcal_calib_gauges.csv exists")
rows = []
for bn, b in BASINS.items():
    for e, (f, cid, per) in RUNS.items():
        d = f"{S}/simulations/mhm/q/{e}/{bn}/{RES}"
        if not os.path.isdir(d):
            print(e, bn, "missing", flush=True)
            continue
        # gauge list of this run's calibration; Default runs use the Q-cal list of their forcing
        cg = calib_gauges(cid or ("exp23" if f == "H" else "exp27"), b) or set()
        meta = pd.read_parquet(f"{d}/meta.parquet")
        for st in meta.index:
            fo = f"{S}/observations/{e}/q/{bn}/data/discharge_{st}.parquet"
            if not os.path.isfile(fo):
                continue
            obs = pd.read_parquet(fo)
            sim = pd.read_parquet(f"{d}/data/discharge_{st}.parquet")
            gid = str(meta.loc[st, "id"])
            rows.append(dict(run=e, forcing=f, basin=bn, station=st, gid=gid, calib=gid in cg,
                             kge_full=kge(obs, sim, *FULL),
                             kge_calper=kge(obs, sim, *per) if per else None))
        print(e, bn, "done", flush=True)
g = pd.DataFrame(rows)
g.to_csv(f"{OUT}/gauge_kge.csv", index=False)
summ = []
for (e, bn), s in g.groupby(["run", "basin"], sort=False):
    c, o = s[s.calib], s[~s.calib]
    summ.append(dict(run=e, basin=bn, n_calib=int(c.kge_full.notna().sum()),
                     kge_calib_calper=c.kge_calper.median(), kge_calib_full=c.kge_full.median(),
                     n_other=int(o.kge_full.notna().sum()), kge_other_full=o.kge_full.median()))
summ = pd.DataFrame(summ)
summ.to_csv(f"{OUT}/qcal_calib_gauges.csv", index=False)
print(summ.to_string(float_format=lambda v: f"{v:.2f}"))
