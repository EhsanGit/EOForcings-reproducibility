#!/usr/bin/env python3
"""
kge_analysis.py

Daily discharge KGE of the EO forcings experiments (mHM) at about 1 km, from the
discharge benchmarking of this study (src/benchmarking: WP5 gauge selection,
gauge correction and observation extraction).

Each experiment is benchmarked over its own common period: 2007-2022 for the
EO-forced runs and the new forward runs, 1990-2022 for exp10 and exp21. To compare
like with like, the KGE is also computed here over one window, 2007-01-01 to
2022-12-31 (--window), directly from the observed and simulated daily series that
the benchmarking saved for each gauge, in the same way as benchmark_performance.py
(series merged on date, at least 2 years of overlap, hydroeval KGE). The
differences below use this window; the difference of the own-period KGE is
given as well.

  1. median daily KGE (and r, alpha, beta) per experiment and basin
  2. dKGE of each calibrated experiment against the reference of its family,
     on the gauges both evaluate (paired):
       x1-x4 (EO forcing, RR / HYPER-P):        no Q -> exp30, with Q -> exp40
       x5-x8 (EMO in Po/Rhine, CHIRPS in Tugela): no Q -> exp10, with Q -> exp21
     (3x/5x: no Q; 4x/6x: with Q; 3x/4x SPAEF, 5x/6x PD objective)
  3. exp40 (EO forcing, Q) against exp21 (EMO/CHIRPS, Q)
Per pair and basin: number of common gauges, median KGE of both, median dKGE,
win rate (share of gauges with dKGE > 0) and a Wilcoxon signed-rank p-value.

An experiment that is not yet in the study tree can be taken from the WP5 tree
used for WRR2 (--fallback, default none); the column "source" says where each
value comes from. The two trees can differ in common period and gauge set
(compare_with_wrr2.py).

Inputs:  <saves>/performance/mhm/q/<exp>/<basin>/<res>/performance.csv  (aggregation "daily")
         <saves>/observations/<exp>/q/<basin>/data/discharge_<gauge>.parquet
         <saves>/simulations/mhm/q/<exp>/<basin>/<res>/data/discharge_<gauge>.parquet
         --extra TREE (optional): a further save tree, e.g. a provisional benchmarking
         run of one experiment; used for experiments that the study tree does not have
Outputs (--out, existing files are not replaced unless --overwrite):
  median_kge_1km.csv         experiment, basin, n_gauges, median kge/r/alpha/beta over the window,
                             median KGE over the own period, design, source
  delta_kge_gauges_1km.csv   per gauge: experiment, reference, basin, station, kge, kge_ref, dkge
                             (window) and dkge_own_period
  delta_kge_summary_1km.csv  per experiment and basin: dKGE against the family reference
  exp40_vs_exp21_1km.csv     per basin: exp40 against exp21

Usage (EVE):
  export LD_LIBRARY_PATH=/global/apps/modiri/conda_envs/4dhydro_wp5_env/lib
  /global/apps/modiri/conda_envs/4dhydro_wp5_env/bin/python kge_analysis.py [--out DIR] [--extra TREE] [--fallback exp40]

Author: Ehsan Modiri - UFZ
Date: 2026-10-19
Q-cal swap (2026-12-04): the references with Q are the virtual runs qcalH / qcalE of _qcal.py
(exp23 / exp27, 1 km, 2016-2021; Rhine H still exp40). The column "src" names the experiment
whose files were read. exp40 and exp21 stay as "reference_long" for the period sensitivity.
"""

import argparse
import datetime as dt
import os
import warnings

import hydroeval as he
import pandas as pd
from scipy.stats import wilcoxon

from _qcal import source

STUDY = "/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings"
WRR2 = "/data/4dhydro/data/processed/tier2/saves_eo_alternative"
OUT = f"{STUDY}/analysis"
BASINS = ["po", "rhine", "tugela"]
COLS = ["kge", "kge_r", "kge_alpha", "kge_beta"]
MIN_OVERLAP = 365 * 2  # days, as in benchmark_performance.py

# experiment -> (group, forcing, targets, objective)
DESIGN = {
    "exp10": ("reference", "EMO/CHIRPS", "-", "-"),
    "qcalE": ("reference", "EMO/CHIRPS", "Q", "-"),
    "exp30": ("reference", "EO", "-", "-"),
    "qcalH": ("reference", "EO", "Q", "-"),
    # earlier Q-cal (0.0625 deg, longer periods): calibration-period sensitivity only
    "exp21": ("reference_long", "EMO/CHIRPS", "Q", "-"),
    "exp40": ("reference_long", "EO", "Q", "-"),
}
for objective, first in (("SPAEF", 3), ("PD", 5)):
    for q, decade in (("", first), ("+Q", first + 1)):
        for forcing, offset in (("EO", 0), ("EMO/CHIRPS", 4)):
            for digit, target in ((1, "SM"), (2, "ET"), (4, "SM+ET")):
                DESIGN[f"exp{decade}{digit + offset}"] = (
                    "with Q" if q else "without Q", forcing, target + q, objective)
# calibrated with the WRR2 set-up already (exp31-exp44); the others are new in this study
WRR2_EXPERIMENTS = {"exp31", "exp32", "exp34", "exp41", "exp42", "exp44"}


def reference_of(exp):
    group, forcing, _, _ = DESIGN[exp]
    if group.startswith("reference"):
        return None
    if group == "with Q":
        return "qcalH" if forcing == "EO" else "qcalE"
    return "exp30" if forcing == "EO" else "exp10"


def load(res, extra, fallback):
    """Daily per-gauge scores of the own period: experiment, basin, station, kge, ..., source, tree."""
    trees = [("study", STUDY)] + ([("extra", extra)] if extra else []) + [("wrr2", WRR2)]
    rows = []
    for exp in DESIGN:
        for basin in BASINS:
            for label, tree in trees:
                if label == "wrr2" and exp not in fallback:
                    continue
                src = source(exp, basin)
                f = f"{tree}/performance/mhm/q/{src}/{basin}/{res}/performance.csv"
                if os.path.isfile(f):
                    p = pd.read_csv(f).query("aggregation == 'daily'")
                    rows.append(p[["station"] + COLS].assign(experiment=exp, basin=basin, source=label, tree=tree, src=src))
                    break
    return pd.concat(rows, ignore_index=True)


def kge(obs, sim):
    """Daily KGE as in benchmark_performance.py; None if the overlap is too short."""
    d = pd.merge(obs, sim, on="date").rename(columns={"discharge_x": "observed", "discharge_y": "simulated"})
    if d.index.size < MIN_OVERLAP:
        return None
    d["agg"] = [dt.datetime.strftime(x, "%Y%m%d") for x in d["date"]]
    d = d.groupby("agg").aggregate({"date": "min", "observed": "mean", "simulated": "mean"})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        k, r, a, b = he.evaluator(he.kge, d["simulated"], d["observed"])
    return dict(kge=k[0], kge_r=r[0], kge_alpha=a[0], kge_beta=b[0])


def window_scores(p, res, window):
    """KGE of every gauge in p over the window, from the saved observed and simulated series."""
    start, end = pd.Timestamp(window[0]), pd.Timestamp(window[1])
    rows = []
    for (exp, basin, tree, source, src), g in p.groupby(["experiment", "basin", "tree", "source", "src"]):
        for i in g.station:
            fo = f"{tree}/observations/{src}/q/{basin}/data/discharge_{i}.parquet"
            fs = f"{tree}/simulations/mhm/q/{src}/{basin}/{res}/data/discharge_{i}.parquet"
            if not (os.path.isfile(fo) and os.path.isfile(fs)):
                print(f"{exp} {basin} gauge {i}: saved series missing, skipped")
                continue
            obs, sim = pd.read_parquet(fo), pd.read_parquet(fs)
            obs = obs[(obs.date >= start) & (obs.date <= end)]
            sim = sim[(sim.date >= start) & (sim.date <= end)]
            k = kge(obs, sim)
            if k is not None:
                rows.append(dict(experiment=exp, basin=basin, station=i, source=source, src=src, **k))
    return pd.DataFrame(rows)


def paired(p, own, a, b):
    key = ["basin", "station"]
    x = p[p.experiment == a].set_index(key)
    y = p[p.experiment == b].set_index(key)
    both = x.index.intersection(y.index)
    d = x.loc[both, COLS].join(y.loc[both, COLS], rsuffix="_ref")
    d["dkge"] = d.kge - d.kge_ref
    xo = own[own.experiment == a].set_index(key).kge
    yo = own[own.experiment == b].set_index(key).kge
    d["dkge_own_period"] = xo.reindex(both) - yo.reindex(both)
    d["source"] = x.loc[both, "source"] + "/" + y.loc[both, "source"]
    return d.reset_index().assign(experiment=a, reference=b)


def summary(d):
    rows = []
    for (exp, ref, basin), g in d.groupby(["experiment", "reference", "basin"]):
        v = g.dkge.dropna()
        try:
            pval = wilcoxon(v).pvalue if len(v) >= 10 else float("nan")
        except ValueError:
            pval = float("nan")
        rows.append(dict(experiment=exp, reference=ref, basin=basin, n_gauges=len(g),
                         median_kge=g.kge.median(), median_kge_ref=g.kge_ref.median(),
                         median_dkge=v.median(), win_rate=(v > 0).mean(), wilcoxon_p=pval,
                         median_dkge_own_period=g.dkge_own_period.median(),
                         median_r=g.kge_r.median(), median_r_ref=g.kge_r_ref.median(),
                         median_alpha=g.kge_alpha.median(), median_alpha_ref=g.kge_alpha_ref.median(),
                         median_beta=g.kge_beta.median(), median_beta_ref=g.kge_beta_ref.median(),
                         source=g.source.iloc[0]))
    return pd.DataFrame(rows)


def save(df, path, overwrite):
    if os.path.exists(path) and not overwrite:
        raise SystemExit(f"{path} exists; use --overwrite or another --out")
    df.to_csv(path, index=False)
    print(f"-> {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--resolution", default="0p015625deg")
    ap.add_argument("--window", default="2007-01-01,2022-12-31", help="start,end of the common evaluation window")
    ap.add_argument("--extra", default=None, help="further save tree, used after the study tree")
    ap.add_argument("--fallback", default="", help="experiments that may come from the WRR2 tree, e.g. exp40")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    fallback = {e for e in a.fallback.split(",") if e}
    window = tuple(a.window.split(","))
    own = load(a.resolution, a.extra, fallback)
    p = window_scores(own, a.resolution, window)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)

    g = p.groupby(["experiment", "basin"])
    m = g[COLS].median().add_prefix("median_")
    m.insert(0, "n_gauges", g.size())
    go = own.groupby(["experiment", "basin"])
    m["n_gauges_own_period"] = go.size()
    m["median_kge_own_period"] = go.kge.median()
    m["source"] = g.source.first()
    m = m.reset_index()
    design = pd.DataFrame.from_dict(DESIGN, orient="index", columns=["group", "forcing", "targets", "objective"])
    m = m.join(design, on="experiment")
    save(m, f"{a.out}/median_kge_1km.csv", a.overwrite)
    print(f"median daily KGE, {window[0]}..{window[1]}")
    print(m.pivot(index="experiment", columns="basin", values="median_kge").round(3).to_string())
    missing = sorted(set(DESIGN) - set(p.experiment))
    if missing:
        print(f"not available: {missing}")
    other = m[m.source != "study"][["experiment", "basin", "source"]]
    if len(other):
        print(f"not from the study tree:\n{other.to_string(index=False)}")

    exps = sorted(e for e in set(p.experiment) if not DESIGN[e][0].startswith("reference") and reference_of(e) in set(p.experiment))
    d = pd.concat([paired(p, own, e, reference_of(e)) for e in exps], ignore_index=True)
    save(d[["experiment", "reference", "basin", "station", "kge", "kge_ref", "dkge", "dkge_own_period", "source"]],
         f"{a.out}/delta_kge_gauges_1km.csv", a.overwrite)
    s = summary(d)
    s.insert(2, "new_in_study", ~s.experiment.isin(WRR2_EXPERIMENTS))
    save(s, f"{a.out}/delta_kge_summary_1km.csv", a.overwrite)
    print(s.pivot(index=["experiment", "reference"], columns="basin", values="median_dkge").round(3).to_string())

    if {"qcalH", "qcalE"} <= set(p.experiment):
        c = summary(paired(p, own, "qcalH", "qcalE"))
        save(c, f"{a.out}/qcalH_vs_qcalE_1km.csv", a.overwrite)
        print(c[["basin", "n_gauges", "median_kge", "median_kge_ref", "median_dkge", "win_rate",
                 "wilcoxon_p", "median_dkge_own_period", "source"]].round(4).to_string(index=False))
    else:
        print("qcalH or qcalE not available: no qcalH_vs_qcalE_1km.csv")


if __name__ == "__main__":
    main()
