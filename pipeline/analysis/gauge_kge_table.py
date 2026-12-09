#!/usr/bin/env python3
"""
gauge_kge_table.py

Per-gauge daily KGE and its components (r, alpha, beta) of every experiment and
basin over the common window (2007-01-01 to 2022-12-31), with the same steps as
kge_analysis.py (load, window_scores). kge_analysis.py keeps only medians and the
KGE of the paired gauges; the figures need the full distribution of every
experiment, including the references, and the components of each gauge.

Inputs:  as kge_analysis.py (study save tree; --extra for the provisional exp40)
Outputs: <out>/kge_gauges_window_1km.csv
           experiment, basin, station, kge, kge_r, kge_alpha, kge_beta, source,
           group, forcing, targets, objective
         The file is not replaced if it exists, unless --overwrite.

Usage (EVE, in the run copy next to kge_analysis.py):
  export LD_LIBRARY_PATH=/global/apps/modiri/conda_envs/4dhydro_wp5_env/lib
  /global/apps/modiri/conda_envs/4dhydro_wp5_env/bin/python gauge_kge_table.py \
      --extra /work/modiri/4dhydro/eo_forcings/provisional_exp40/tree/saves_eo_forcings

Author: Ehsan Modiri - UFZ
Date: 2026-10-20
"""

import argparse
import os

import pandas as pd

from kge_analysis import DESIGN, OUT, load, window_scores


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--resolution", default="0p015625deg")
    ap.add_argument("--window", default="2007-01-01,2022-12-31")
    ap.add_argument("--extra", default=None)
    ap.add_argument("--fallback", default="")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    path = f"{a.out}/kge_gauges_window_1km.csv"
    if os.path.exists(path) and not a.overwrite:
        raise SystemExit(f"{path} exists; use --overwrite or another --out")
    fallback = {e for e in a.fallback.split(",") if e}
    own = load(a.resolution, a.extra, fallback)
    p = window_scores(own, a.resolution, tuple(a.window.split(",")))
    design = pd.DataFrame.from_dict(DESIGN, orient="index", columns=["group", "forcing", "targets", "objective"])
    p = p.join(design, on="experiment").sort_values(["experiment", "basin", "station"])
    os.makedirs(a.out, exist_ok=True)
    p.to_csv(path, index=False)
    print(f"-> {path}")
    print(p.groupby(["experiment", "basin"]).size().unstack().to_string())


if __name__ == "__main__":
    main()
