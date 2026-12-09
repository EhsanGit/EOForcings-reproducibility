#!/usr/bin/env python3
"""
significance_analysis.py

Multiple-testing correction and bootstrap confidence intervals for every paired
discharge-KGE contrast of the EO forcings study (daily KGE, about 1 km, common
window 2007-2022, from kge_gauges_window_1km.csv of gauge_kge_table.py).

Contrasts (a - b, paired by gauge on the stations both evaluate), per basin:
  reference   each EO-target run against the reference with the same forcing
              (x1-x4: exp30 without Q, exp40 with Q; x5-x8: exp10 / exp21)    24 x 3 = 72
  forcing     HYPER-P - EMO-1/CHIRPS of the references (exp30-exp10, exp40-exp21)  2 x 3 = 6
  objective   PD - SPAEF, same forcing and targets (5x-3x, 6x-4x)              12 x 3 = 36
  forcing_cal HYPER-P - EMO-1/CHIRPS, same objective and targets (x1-x5, x2-x6, x4-x8)
                                                                               12 x 3 = 36
  in total 150 tests (the contrasts of fig03, fig04, fig05 and figS3).

Per contrast: n, median dKGE, win rate (share of gauges with dKGE > 0), two-sided
Wilcoxon signed-rank p (as the figures), and
  p_bh         Benjamini-Hochberg adjusted p over all 150 tests (one family: every
               contrast reported in the paper, all basins together); used in the
               figures and the text
  p_bh_family  BH adjusted p within the contrast family (column "family"), for comparison
  bootstrap 95 % percentile intervals of the median dKGE and of the win rate:
               gauges resampled with replacement within the basin, 2000 resamples,
               fixed seed (--seed), paired (a gauge keeps both of its values)
  robust       p_bh < 0.05 and the bootstrap interval of the median excludes 0

Inputs:  <analysis>/kge_gauges_window_1km.csv
Outputs: <out>/delta_kge_significance_1km.csv (not replaced unless --overwrite)

Usage (EVE):
  export LD_LIBRARY_PATH=/global/apps/modiri/conda_envs/4dhydro_wp5_env/lib
  /global/apps/modiri/conda_envs/4dhydro_wp5_env/bin/python significance_analysis.py

Author: Ehsan Modiri - UFZ
Date: 2026-10-20
"""

import argparse
import os

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ANALYSIS = "/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings/analysis"
BASINS = ["po", "rhine", "tugela"]
PROVISIONAL = set()   # exp40 restored and benchmarked in the study tree (21 Oct 2026); was {"exp40"}
N_BOOT = 2000
SEED = 20261020


def reference_of(exp):
    dec, dig = int(exp[3]), int(exp[4])
    eo = dig <= 4
    if dec in (4, 6):
        return "qcalH" if eo else "qcalE"
    return "exp30" if eo else "exp10"


def contrasts():
    """(family, a, b) of every contrast, in the order of the figures."""
    out = []
    for dec in (3, 4, 5, 6):
        for dig in (1, 2, 4, 5, 6, 8):
            e = f"exp{dec}{dig}"
            out.append(("reference", e, reference_of(e)))
    out += [("forcing", "exp30", "exp10"), ("forcing", "qcalH", "qcalE")]
    for pd_dec, sp_dec in ((5, 3), (6, 4)):
        for dig in (1, 2, 4, 5, 6, 8):
            out.append(("objective", f"exp{pd_dec}{dig}", f"exp{sp_dec}{dig}"))
    for dec in (3, 4, 5, 6):
        for a, b in ((1, 5), (2, 6), (4, 8)):
            out.append(("forcing_cal", f"exp{dec}{a}", f"exp{dec}{b}"))
    return out


def bh(p):
    """Benjamini-Hochberg adjusted p-values (NaN kept as NaN)."""
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    v = p[ok]
    m = len(v)
    if m:
        order = np.argsort(v)
        ranked = v[order] * m / np.arange(1, m + 1)
        adj = np.minimum.accumulate(ranked[::-1])[::-1]
        res = np.empty(m)
        res[order] = np.minimum(adj, 1.0)
        q[ok] = res
    return q


def paired(g, a, b, basin):
    x = g[(g.experiment == a) & (g.basin == basin)].set_index("station").kge
    y = g[(g.experiment == b) & (g.basin == basin)].set_index("station").kge
    s = x.index.intersection(y.index)
    d = (x.loc[s] - y.loc[s]).to_numpy(float)
    return d[np.isfinite(d)]


def boot(d, rng, n_boot):
    idx = rng.integers(0, len(d), size=(n_boot, len(d)))
    s = d[idx]
    med = np.median(s, axis=1)
    win = (s > 0).mean(axis=1)
    return np.percentile(med, [2.5, 97.5]), np.percentile(win, [2.5, 97.5])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis", default=ANALYSIS, help="folder with kge_gauges_window_1km.csv")
    ap.add_argument("--out", default=None, help="output folder (default: --analysis)")
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    out = a.out or a.analysis
    path = os.path.join(out, "delta_kge_significance_1km.csv")
    if os.path.exists(path) and not a.overwrite:
        raise SystemExit(f"{path} exists; use --overwrite or another --out")

    g = pd.read_csv(os.path.join(a.analysis, "kge_gauges_window_1km.csv"))
    rng = np.random.default_rng(a.seed)
    rows = []
    for family, ea, eb in contrasts():
        for basin in BASINS:
            d = paired(g, ea, eb, basin)
            p = np.nan
            if len(d) >= 10 and np.any(d != 0):
                p = wilcoxon(d).pvalue
            (m_lo, m_hi), (w_lo, w_hi) = boot(d, rng, a.n_boot) if len(d) else ((np.nan,) * 2,) * 2
            rows.append(dict(family=family, experiment=ea, reference=eb, basin=basin, n_gauges=len(d),
                             median_dkge=np.median(d), median_dkge_lo=m_lo, median_dkge_hi=m_hi,
                             win_rate=(d > 0).mean(), win_rate_lo=w_lo, win_rate_hi=w_hi,
                             wilcoxon_p=p, provisional=bool({ea, eb} & PROVISIONAL)))
    s = pd.DataFrame(rows)
    s.insert(s.columns.get_loc("wilcoxon_p") + 1, "p_bh", bh(s.wilcoxon_p))
    s.insert(s.columns.get_loc("p_bh") + 1, "p_bh_family", np.nan)
    for fam, idx in s.groupby("family").groups.items():
        s.loc[idx, "p_bh_family"] = bh(s.loc[idx, "wilcoxon_p"])
    s["robust"] = (s.p_bh < 0.05) & ((s.median_dkge_lo > 0) | (s.median_dkge_hi < 0))
    s["n_boot"], s["seed"] = a.n_boot, a.seed
    os.makedirs(out, exist_ok=True)
    s.to_csv(path, index=False)
    print(f"-> {path}")
    print(f"{len(s)} tests; p < 0.05: {(s.wilcoxon_p < 0.05).sum()}, p_bh < 0.05: {(s.p_bh < 0.05).sum()}, "
          f"robust: {s.robust.sum()}")
    lost = s[(s.wilcoxon_p < 0.05) & ~(s.p_bh < 0.05)]
    print("significant before, not after BH:")
    print(lost[["family", "experiment", "reference", "basin", "n_gauges", "median_dkge", "win_rate",
                "wilcoxon_p", "p_bh"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
