#!/usr/bin/env python3
"""
00_make_simulation_links.py

Builds the simulation tree that the benchmarking of this study reads:
  /data/4dhydro/data/processed/eo_forcings/simulations/mhm/<exp>/<file>.nc
Each file is a link to the mHM delivery file that the WP5 tier-2 tree links
(/data/4dhydro/data/processed/tier2/simulations/mhm/<exp>/), so nothing is
copied. Only mHM is linked: the common period and mask of an experiment are
then defined by mHM alone, for the reference experiments as for the new ones.

Usage (EVE):
  python 00_make_simulation_links.py                  # all experiments below
  python 00_make_simulation_links.py exp35,exp36      # selected experiments
Existing links are kept.

Author: Ehsan Modiri - UFZ
Date:   2026-10-16
"""

import glob
import os
import sys

TIER2 = "/data/4dhydro/data/processed/tier2/simulations/mhm"
ROOT = "/data/4dhydro/data/processed/eo_forcings/simulations/mhm"
REFERENCE = ["exp10", "exp20", "exp21", "exp30", "exp31", "exp32", "exp33", "exp34",
             "exp40", "exp41", "exp42", "exp44"]
NEW = ["exp35", "exp36", "exp38", "exp45", "exp46", "exp48", "exp51", "exp52", "exp54",
       "exp55", "exp56", "exp58", "exp61", "exp62", "exp64", "exp65", "exp66", "exp68"]


def main():
    exps = sys.argv[1].split(",") if len(sys.argv) > 1 else REFERENCE + NEW
    for exp in exps:
        files = sorted(glob.glob(f"{TIER2}/{exp}/*.nc"))
        os.makedirs(f"{ROOT}/{exp}", exist_ok=True)
        made = 0
        for f in files:
            link = f"{ROOT}/{exp}/{os.path.basename(f)}"
            if not os.path.lexists(link):
                os.symlink(os.path.realpath(f), link)
                made += 1
        print(f"{exp}: {len(files)} files, {made} new links")


if __name__ == "__main__":
    main()
