#!/usr/bin/env python3
"""
qcal_compose.py: adds the Q-cal rows (qcalH, qcalE of _qcal.py) to the process tables that
are computed per experiment: the rows of the source experiment of each basin (exp23 / exp27,
Rhine H exp40) are copied with experiment = qcalH / qcalE and src = source experiment.
The other rows are kept unchanged. Writes new files only.

  python3 qcal_compose.py --table OLD.csv [--extra NEW_PARTS.csv ...] --out NEW.csv [--calib]
  --calib: the table is keyed by calibration id (dds_convergence: exp20 for exp21).
Author: Ehsan Modiri - UFZ, 2026-12-04
"""
import argparse
import os

import pandas as pd

from _qcal import QCAL

ap = argparse.ArgumentParser()
ap.add_argument("--table", required=True)
ap.add_argument("--extra", nargs="*", default=[])
ap.add_argument("--out", required=True)
a = ap.parse_args()
if os.path.exists(a.out):
    raise SystemExit(f"{a.out} exists")
d = pd.concat([pd.read_csv(a.table)] + [pd.read_csv(f) for f in a.extra], ignore_index=True)
d = d[~d.experiment.isin(QCAL)]
d = d.drop_duplicates(subset=[c for c in ("experiment", "basin", "variable", "iteration") if c in d.columns], keep="last")
add = []
for q, m in QCAL.items():
    for basin, src in m.items():
        r = d[(d.experiment == src) & (d.basin == basin)].copy()
        if r.empty:
            print(f"{q} {basin}: no rows of {src}")
            continue
        add.append(r.assign(experiment=q, src=src))
out = pd.concat([d] + add, ignore_index=True)
out.to_csv(a.out, index=False)
print(f"-> {a.out}: {len(d)} rows + {sum(len(x) for x in add)} Q-cal rows")
