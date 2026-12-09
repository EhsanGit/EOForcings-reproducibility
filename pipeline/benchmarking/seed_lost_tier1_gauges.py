#!/usr/bin/env python3
"""
30_seed_staging_observations.py  (in the study repos: seed_lost_tier1_gauges.py)

Runs between step 3 (preprocess_observed_metadata.py) and step 4
(preprocess_observed_data.py) of tier2_benchmarking, for a save tree that is
being (re)built: the staging rebuild of saves_eo_alternative, or the save
tree of a study (saves_eo_forcings, saves_snow).

Some tier-1 gauge files were lost in the September 2026 EVE crash, and step 4
would stop at the first of them. Step 4 writes the tier-1 series of a gauge cut
to the common period of the experiment, so for every gauge of the new
meta.parquet whose tier-1 file is missing:
  - seed:  take the series of the same gauge from saves_eo_alternative (any
           experiment) whose period covers the new period, and cut it to the
           new period (a copy when the periods are equal); this is what step 4
           would write from the tier-1 file. Step 4 then skips the gauge.
  - drop:  if no such series exists, remove the gauge from the new
           meta.parquet (the full one is kept as meta_full.parquet)
Gauges with a tier-1 file are left to step 4. saves_eo_alternative is only read;
existing files are never replaced.

Usage (EVE):
  python 30_seed_staging_observations.py exp33                       # staging rebuild of saves_eo_alternative
  python seed_lost_tier1_gauges.py exp35 --saves /data/4dhydro/data/processed/eo_forcings/saves_eo_forcings
Log: <saves>/seed_lost_tier1_gauges_<exp>.log (appended)

Author: Ehsan Modiri - UFZ
Date:   2026-10-16
"""

import argparse
import datetime as dt
import glob
import os
import shutil

import pandas as pd

TIER1 = "/data/4dhydro/data/processed/tier1/observations/q"
DONORS = "/data/4dhydro/data/processed/tier2/saves_eo_alternative"
STAGE = "/data/4dhydro/data/processed/tier2/saves_eo_alternative_restore"


def tier1_file(row):
    t, i = row["type"], row["id"]
    d = f"{TIER1}/{t}"
    return {"GRDC": f"{d}/data/{i}_Q_Day.Cmd.txt",
            "Arpa_Emilia_Romagna": f"{d}/data/{i}.csv",
            "Trento": f"{d}/data/discharge_po_river.csv",
            "CAMELS-CH": f"{d}/time_series/observation_based/CAMELS_CH_obs_based_{i}.csv",
            "CAMELS-GB": f"{d}/data/timeseries/CAMELS_GB_hydromet_timeseries_{i}_19701001-20150930.csv",
            "DWS": f"{d}/data/{i}.csv",
            "LamaH": f"{d}/D_gauges/2_timeseries/daily/ID_{i}.csv"}.get(t)


def period(root, exp, region):
    f = f"{root}/common/{exp}/q/{region}/period.csv"
    if not os.path.isfile(f):
        return None
    p = pd.read_csv(f, parse_dates=["start", "end"]).iloc[0]
    return p["start"], p["end"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("experiment")
    ap.add_argument("--saves", default=STAGE, help="save tree being built (default: staging rebuild of saves_eo_alternative)")
    a = ap.parse_args()
    exp = a.experiment
    tier1_meta = pd.read_parquet(f"{TIER1}/meta.parquet")
    log = open(f"{a.saves}/seed_lost_tier1_gauges_{exp}.log", "a")
    log.write(f"# {dt.datetime.now():%F %T} {exp}, donors from {DONORS}\n")
    for meta_file in sorted(glob.glob(f"{a.saves}/observations/{exp}/q/*/meta.parquet")):
        region = meta_file.split("/")[-2]
        meta = pd.read_parquet(meta_file)
        new = period(a.saves, exp, region)
        drop, seeded = [], 0
        for idx in meta.index:
            src = tier1_file(tier1_meta.loc[idx]) if idx in tier1_meta.index else None
            if src and os.path.isfile(src):
                continue
            out = f"{a.saves}/observations/{exp}/q/{region}/data/discharge_{idx}.parquet"
            if os.path.exists(out):
                continue
            # donors: same gauge in saves_eo_alternative, same experiment first, period covering the new one
            files = sorted(glob.glob(f"{DONORS}/observations/exp*/q/{region}/data/discharge_{idx}.parquet"),
                           key=lambda f: f.split("/observations/")[1].split("/")[0] != exp)
            donor = None
            for f in files:
                p = period(DONORS, f.split("/observations/")[1].split("/")[0], region)
                if new and p and p[0] <= new[0] and p[1] >= new[1]:
                    donor, equal = f, p == new
                    break
            if donor:
                os.makedirs(os.path.dirname(out), exist_ok=True)
                if equal:
                    shutil.copyfile(donor, out)
                else:
                    d = pd.read_parquet(donor)
                    d[(d["date"] >= new[0]) & (d["date"] <= new[1])].to_parquet(out)
                log.write(f"seed\t{out}\t{donor}\t{'copy' if equal else 'cut'}\n")
                seeded += 1
            else:
                drop.append(idx)
                log.write(f"drop\t{exp}\t{region}\t{idx}\t{tier1_meta.loc[idx, 'type'] if idx in tier1_meta.index else '?'}\n")
        if drop:
            full = meta_file.replace("meta.parquet", "meta_full.parquet")
            if not os.path.exists(full):
                shutil.copyfile(meta_file, full)
            meta.drop(index=drop).to_parquet(meta_file)
        print(f"{exp} {region}: {len(meta)} gauges, {seeded} seeded from saved series, "
              f"{len(drop)} dropped (tier-1 file lost, no saved series)")
    log.close()


if __name__ == "__main__":
    main()
