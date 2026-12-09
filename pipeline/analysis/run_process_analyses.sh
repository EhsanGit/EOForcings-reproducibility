#!/bin/bash
#SBATCH -o /work/modiri/4dhydro/eo_forcings/logs/%x-%A_%a.log
#SBATCH -t 0-08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
# -----------------------------------------------------------------------------
# run_process_analyses.sh
#
# Process diagnostics of the EO forcings study into one new folder of the study
# save tree (nothing existing is replaced).
#   sbatch -J proc_main run_process_analyses.sh main
#       export_geometry.py, dds_convergence.py, flow_regime_skill.py, precipitation_forcing.py
#   sbatch -J proc_eo --array=0-27 run_process_analyses.sh eo
#       eo_target_skill.py, one experiment per task
#   sbatch -J proc_eo_combine run_process_analyses.sh combine
#   sbatch -J proc_lowflow --cpus-per-task=8 --mem-per-cpu=4G run_process_analyses.sh lowflow
#       low_flow_bias.py (linear low-flow volume bias, Q95, Q05, seasonal volume bias)
#
# Author: Ehsan Modiri - UFZ
# Date:   2026-10-21
# -----------------------------------------------------------------------------
set -euo pipefail
ENV=/global/apps/modiri/conda_envs/4dhydro_wp5_env
PY=$ENV/bin/python
export LD_LIBRARY_PATH=$ENV/lib:${LD_LIBRARY_PATH:-}
OUT=/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings/analysis_process_20261021
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
mkdir -p "$OUT"

case $1 in
  main)
    $PY export_geometry.py --out "$OUT"
    $PY dds_convergence.py --out "$OUT"
    $PY flow_regime_skill.py --out "$OUT"
    $PY precipitation_forcing.py --out "$OUT" --masks "$OUT/basin_masks_1km.npz"
    ;;
  eo)
    $PY eo_target_skill.py --exp "$SLURM_ARRAY_TASK_ID" --out "$OUT/eo_target_parts"
    ;;
  combine)
    $PY eo_target_skill.py --combine --out "$OUT"
    ;;
  lowflow)
    $PY low_flow_bias.py --out "$OUT" --workers "${SLURM_CPUS_PER_TASK:-8}"
    ;;
esac
