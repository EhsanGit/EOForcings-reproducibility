#!/usr/bin/env python3
"""
dds_convergence.py

Convergence and computational cost of the DDS calibrations of the EO forcings
study (exp20 and exp40 at 0.0625 deg, run02; exp31-exp68 at 0.015625 deg, run04).

From dds_results.out (iteration, best objective so far, parameters) the trace of
the objective is read and normalised by its total improvement,
  f(i) = (OF_0 - OF_i) / (OF_0 - OF_end),
and the first iteration with f >= 0.90, 0.95 and 0.99 is reported. From the job
log of the calibration (exe_run0X_<label>/*.log, bash "time" output) and its
submit.sh, the wall time, the CPU time (user + sys), the number of CPUs and the
CPU efficiency (CPU time / (wall time x CPUs)) are reported.

Inputs:  /data/4dhydro/mhm_output/tier2/<exp>/<basin id>/[opt/]output_run0X_*/dds_results.out
         /data/4dhydro/mhm_output/tier2/<exp>/<basin id>/[opt/]exe_run0X_*/{*.log,submit.sh,mhm.nml}
Outputs (--out, not replaced unless --overwrite):
  dds_traces.csv        experiment, basin, iteration, of
  calibration_cost.csv  experiment, basin, resolution, n_iter, of_start, of_end, iter_90/95/99,
                        wall_h, cpu_h, n_cpu, cpu_efficiency, n_gauges, opti_function

Author: Ehsan Modiri - UFZ
Date: 2026-10-21
"""

import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

ROOT = "/data/4dhydro/mhm_output/tier2"
IDS = {"po": "6348800", "rhine": "6435060", "tugela": "1160880"}
EXPERIMENTS = ["exp20", "exp40", "exp23", "exp27"] + [f"exp{d}{k}" for d in (3, 4, 5, 6) for k in (1, 2, 4, 5, 6, 8)]


def find(exp, bid):
    for pat in (f"{ROOT}/{exp}/{bid}/opt/output_run0*/dds_results.out",
                f"{ROOT}/{exp}/{bid}/output_run0*/dds_results.out"):
        f = sorted(glob.glob(pat))
        if f:
            return f[-1]
    return None


def trace(path):
    it, of = [], []
    for line in open(path):
        t = line.split()
        if len(t) > 2 and re.fullmatch(r"\d+", t[0]):
            it.append(int(t[0])); of.append(float(t[1]))
    return np.array(it), np.array(of)


def seconds(txt):
    m = re.match(r"(\d+)m([\d.]+)s", txt)
    return 60 * int(m.group(1)) + float(m.group(2)) if m else np.nan


def cost(exe):
    out = dict(wall_h=np.nan, cpu_h=np.nan, n_cpu=np.nan, n_gauges=np.nan, opti_function=np.nan)
    logs = sorted(glob.glob(f"{exe}/*.log"))
    if logs:
        t = {k: np.nan for k in ("real", "user", "sys")}
        for line in open(logs[-1], errors="ignore"):
            p = line.split()
            if len(p) == 2 and p[0] in t:
                t[p[0]] = seconds(p[1])
        out["wall_h"] = t["real"] / 3600
        out["cpu_h"] = (t["user"] + t["sys"]) / 3600
    sub = f"{exe}/submit.sh"
    if os.path.isfile(sub):
        m = re.search(r"--cpus-per-task=(\d+)", open(sub).read())
        out["n_cpu"] = int(m.group(1)) if m else np.nan
    nml = f"{exe}/mhm.nml"
    if os.path.isfile(nml):
        txt = open(nml, errors="ignore").read()
        m = re.search(r"^\s*nGaugesTotal\s*=\s*(\d+)", txt, re.M)
        out["n_gauges"] = int(m.group(1)) if m else np.nan
        m = re.search(r"^\s*opti_function\s*=\s*(\d+)", txt, re.M)
        out["opti_function"] = int(m.group(1)) if m else np.nan
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    files = [f"{a.out}/dds_traces.csv", f"{a.out}/calibration_cost.csv"]
    if any(os.path.exists(f) for f in files) and not a.overwrite:
        raise SystemExit(f"output exists in {a.out}")
    traces, rows = [], []
    for exp in EXPERIMENTS:
        for basin, bid in IDS.items():
            f = find(exp, bid)
            if f is None:
                print(f"{exp} {basin}: no dds_results.out")
                continue
            it, of = trace(f)
            traces.append(pd.DataFrame(dict(experiment=exp, basin=basin, iteration=it, of=of)))
            frac = (of[0] - of) / (of[0] - of[-1]) if of[0] != of[-1] else np.ones_like(of)
            first = lambda q: int(it[np.argmax(frac >= q)])
            run = re.search(r"output_(run0\d)", f).group(1)
            exe = os.path.dirname(f).replace("output_", "exe_")
            rows.append(dict(experiment=exp, basin=basin, run=run,
                             resolution="0p0625deg" if run == "run02" else "0p015625deg",
                             n_iter=int(it[-1]), of_start=of[0], of_end=of[-1],
                             iter_90=first(0.90), iter_95=first(0.95), iter_99=first(0.99), **cost(exe)))
    c = pd.DataFrame(rows)
    c["cpu_efficiency"] = c.cpu_h / (c.wall_h * c.n_cpu)
    os.makedirs(a.out, exist_ok=True)
    pd.concat(traces).to_csv(files[0], index=False)
    c.to_csv(files[1], index=False)
    pd.set_option("display.width", 250)
    print(c.round(3).to_string(index=False))
    print("\n".join(f"-> {f}" for f in files))


if __name__ == "__main__":
    main()
