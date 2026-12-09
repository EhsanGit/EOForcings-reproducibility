#!/bin/bash
#SBATCH -o /work/modiri/4dhydro/eo_forcings/logs/%x-%j.log
#SBATCH -t 0-12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=8G
# -----------------------------------------------------------------------------
# run_qcal_swap.sh: all analyses of the paper with the new Q-cal references
# (_qcal.py: exp23 / exp27, 1 km, 2016-2021; Rhine H still exp40) into ONE new folder.
# Nothing existing is replaced. The process tables computed per experiment are taken
# from the earlier folders and only completed with exp23 / exp27 (qcal_compose.py).
#   sbatch -J qcal_swap run_qcal_swap.sh
# Author: Ehsan Modiri - UFZ, 2026-12-04
# -----------------------------------------------------------------------------
set -euo pipefail
ENV=/global/apps/modiri/conda_envs/4dhydro_wp5_env
PY=$ENV/bin/python
export LD_LIBRARY_PATH=$ENV/lib:${LD_LIBRARY_PATH:-}
S=/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings
OUT=$S/analysis_qcal1km_20261204
P21=$S/analysis_process_20261021; P27=$S/analysis_process_20261027; P05=$S/analysis_process_20261105
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
[ -e "$OUT" ] && { echo "$OUT exists"; exit 1; }
mkdir -p "$OUT/dds"

echo "== discharge KGE, references, significance"
$PY kge_analysis.py --out "$OUT"
$PY gauge_kge_table.py --out "$OUT"
$PY significance_analysis.py --analysis "$OUT"
$PY kge_component_change.py --analysis "$OUT" --out "$OUT"
$PY delta_kge_spatial.py --analysis "$OUT" --process "$P21" --out "$OUT"
echo "== flow regime, low flow"
$PY flow_regime_skill.py --out "$OUT" --gauges "$OUT/kge_gauges_window_1km.csv"
$PY low_flow_bias.py --out "$OUT" --gauges "$OUT/kge_gauges_window_1km.csv" --workers 8
echo "== SM / ET agreement and ET volume of exp23, exp27"
for e in exp23 exp27; do
  $PY eo_target_skill.py --exp $e --out "$OUT/eo_target_parts"
  $PY eo_target_volume.py --exp $e --out "$OUT"
done
$PY qcal_compose.py --table "$P27/eo_target_skill_1km.csv" --extra "$OUT"/eo_target_parts/exp2[37].csv --out "$OUT/eo_target_skill_1km.csv"
$PY qcal_compose.py --table "$P05/eo_target_volume_1km.csv" --extra "$OUT"/eo_volume_parts/exp2[37].csv --out "$OUT/eo_target_volume_1km.csv"
echo "== calibration cost and convergence"
$PY dds_convergence.py --out "$OUT/dds"
$PY qcal_compose.py --table "$OUT/dds/calibration_cost.csv" --out "$OUT/calibration_cost.csv"
$PY qcal_compose.py --table "$OUT/dds/dds_traces.csv" --out "$OUT/dds_traces.csv"
echo "done $OUT"
