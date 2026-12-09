#!/bin/bash
#SBATCH -o /work/modiri/4dhydro/eo_forcings/logs/%x-%j.log
#SBATCH -t 4-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=16G
# -----------------------------------------------------------------------------
# 01_run_benchmarking.sh
#
# Discharge benchmarking (KGE) of one experiment of this study, with the
# tier2_benchmarking pipeline copied in this folder (steps 1-8 as in
# tier2_benchmarking/src/preprocessing/README.md, same gauge correction as WRR2).
#
# Reads   /data/4dhydro/data/processed/eo_forcings/simulations/mhm/<exp>/  (00_make_simulation_links.py)
#         /data/4dhydro/data/processed/tier1/observations/                  (gauges, read only)
# Writes  /data/4dhydro/data/processed/eo_forcings/saves_eo_forcings/
#         /data/4dhydro/data/processed/eo_forcings/simulations_mya_eo_forcings/
# Outputs are per experiment and are not overwritten (no --overwrite), except
# steps 6 and 7, which rewrite the files of the experiment they are given.
#
# Usage (EVE, from this folder):
#   sbatch -J bench_exp35 01_run_benchmarking.sh exp35
#   for e in exp35 exp36; do sbatch -J bench_$e 01_run_benchmarking.sh $e; done
#
# Author: Ehsan Modiri - UFZ
# Date:   2026-10-16
# -----------------------------------------------------------------------------
set -euo pipefail

EXP=$1
ENV=/global/apps/modiri/conda_envs/4dhydro_wp5_env
PY=$ENV/bin/python
HERE=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}
export T2B_TIER2_DIRECTORY=/data/4dhydro/data/processed/eo_forcings/
export T2B_DESIRED_NAME=eo_forcings
export LD_LIBRARY_PATH=$ENV/lib:${LD_LIBRARY_PATH:-}
export MPLBACKEND=Agg
SAVES=${T2B_TIER2_DIRECTORY}saves_${T2B_DESIRED_NAME}
PATTERNS=$SAVES/simulation_patterns_${EXP}.parquet
mkdir -p "$SAVES"

step() { echo; echo "=== $(date '+%F %T') $EXP: $* ==="; }

cd "$HERE/preprocessing"
step "1 input check (mask, uparea)"; $PY model_checkup/mask_uparea_checking.py --model mhm --experiment "$EXP"
step "2 common period and mask";     $PY preprocess_common_period_mask.py --experiment "$EXP"
step "3 observation metadata";       $PY preprocess_observed_metadata.py --experiment "$EXP"
step "3b gauges whose tier-1 file was lost"; $PY "$HERE/seed_lost_tier1_gauges.py" "$EXP" --saves "$SAVES"
step "4 observation data";           $PY preprocess_observed_data.py --experiment "$EXP"
step "5 average discharge";          $PY preprocess_average_discharge_simulations.py --model mhm --experiment "$EXP"
step "6 simulation metadata";        $PY preprocess_simulated_metadata.py --model mhm --experiment "$EXP" --patterns-file "$PATTERNS"
step "7 simulation data";            $PY preprocess_simulated_data.py --experiment "$EXP" --patterns-file "$PATTERNS"
cd "$HERE/benchmarking"
step "8 benchmarking (KGE)";         $PY benchmark_performance.py --model mhm --experiment "$EXP" --patterns-file "$PATTERNS"
step "done"
