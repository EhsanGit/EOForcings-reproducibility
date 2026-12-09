# Analysis pipeline

The scripts in this folder produce the derived data from which `build_data.py` builds the data package used by the figure and table scripts of this repository. They run on the full model simulations and the gauge records on the EVE cluster of the UFZ, not on the Zenodo data of this repository. The paths in the scripts are those used for the study; adapt them before use. The mHM set-ups of the calibrations and forward runs are not part of this repository; the calibration namelists and final parameter sets are in `calibration/` of the data package.

All Python steps used the conda environment `4dhydro_wp5_env` (Python with numpy, pandas, xarray, netCDF4, scipy, hydroeval, scikit-learn 1.5). On EVE, scipy needs a newer libstdc++ than the system one: `export LD_LIBRARY_PATH=<conda env>/lib:$LD_LIBRARY_PATH`.

## Folders

| Folder | Content |
|---|---|
| `benchmarking/` | discharge benchmarking of the mHM runs: gauge selection, gauge-to-cell matching, observed and simulated series, `performance.csv` (copy of the 4DHydro WP5 benchmarking workflow) |
| `analysis/` | KGE over the common window, significance, component changes, flow regime, low flow, agreement with the EO targets, ET volume, precipitation of the forcings, DDS convergence and cost, map geometry |
| `europe_2x2/` | catchment drivers and gauge-level analysis of the Europe-wide runs |

## Order of the steps

### 1. Calibrations and forward runs (mHM)

mHM 5.11.3-dev0 with the SPAEF and PD objectives, DDS with 500 iterations, about 1 km (0.015625°) for all EO-target and Q-cal calibrations (the Rhine Q-cal (H), exp40, at 0.0625°). Every parameter set was then run from 2007 to 2022 after a spin-up over 2007–2017. The model output is in `/data/4dhydro/mhm_output/tier2/<exp>/<basin id>/` (basin ids: Po 6348800, Rhine 6435060, Tugela 1160880).

### 2. Benchmarking (`benchmarking/`)

| Step | Script | Output |
|---|---|---|
| 1 | `python 00_make_simulation_links.py [exp35,exp36,...]` | links to the mHM discharge files in `/data/4dhydro/data/processed/eo_forcings/simulations/mhm/<exp>/` |
| 2 | `sbatch -J bench_<exp> 01_run_benchmarking.sh <exp>` | steps 1–8 of the WP5 benchmarking (common period and mask, gauges inside the basin, observed series, mean discharge, gauge-to-cell matching, simulated series, scores) into `saves_eo_forcings/`; ends with `performance/mhm/q/<exp>/<basin>/<res>/performance.csv` |

Gauge-to-cell matching: the nearest cell is taken first; if the gauge has an upstream area, the cells within 0.25° whose simulated upstream area is within 10 % of it are candidates, otherwise all cells within 0.25°, and among them the cell whose mean discharge is closest to the observed mean is used. Only mHM is linked, so the common period and mask of every experiment are those of mHM alone. `seed_lost_tier1_gauges.py` (step 3b of `01_run_benchmarking.sh`) fills in gauge series that were lost in a failure of the cluster in September 2026 from the series saved for an earlier study, cut to the period of this study.

### 3. Analysis (`analysis/`)

The final tables of the paper are in `saves_eo_forcings/analysis_qcal1km_20261204/`, written by `run_qcal_swap.sh`. The precipitation, gauge coordinates and basin masks come from the earlier folder `analysis_process_20261021/` (`run_process_analyses.sh`), and the process tables computed per experiment are taken from there and completed with the Q-cal runs (`qcal_compose.py`). `_qcal.py` defines the Q-cal labels `qcalH` (exp23; Rhine exp40) and `qcalE` (exp27).

| Script | Output | Content |
|---|---|---|
| `kge_analysis.py` | `median_kge_1km.csv`, `delta_kge_*_1km.csv` | daily KGE over the common window 2007–2022, recomputed from the saved series as in `benchmark_performance.py` (at least two years of overlap) |
| `gauge_kge_table.py` | `kge_gauges_window_1km.csv` | KGE, r, α, β per gauge, experiment and basin |
| `significance_analysis.py` | `delta_kge_significance_1km.csv` | the 150 paired contrasts: median ΔKGE, win rate, bootstrap intervals, Wilcoxon p, Benjamini–Hochberg adjusted p |
| `kge_component_change.py` | `kge_component_change_1km.csv` | changes of r, α, β, α\*, β\* and the dominant component of the same contrasts |
| `delta_kge_spatial.py` | `delta_kge_spatial_1km.csv` | ΔKGE by region and river size (Table E1) |
| `flow_regime_skill.py` | `flow_regime_gauges_1km.csv`, `flow_regime_median_1km.csv` | seasonal KGE, FHV, FMS, FLV, Richards–Baker flashiness |
| `low_flow_bias.py` | `low_flow_gauges_1km.csv` | linear low-flow volume bias (BLV), Q95 and Q05 ratios, seasonal volume bias |
| `eo_target_skill.py` | `eo_target_skill_1km.csv` | monthly SPAEF, correlation and anomaly correlation of the simulated SM and ET against the targets |
| `eo_target_volume.py` | `eo_target_volume_1km.csv` | volume of the simulated ET against the ET target |
| `precipitation_forcing.py` | `precip_basin_annual.csv`, `precip_basin_monthly.csv`, `precip_mean_annual_1km.npz` | precipitation of both forcings as read by mHM |
| `dds_convergence.py` | `dds_traces.csv`, `calibration_cost.csv` | DDS traces, iterations to 90/95/99 % of the improvement, wall and CPU time |
| `export_geometry.py` | `gauge_coordinates.csv`, `basin_masks_1km.npz` | gauge coordinates and 1 km basin masks |
| `qcal_compose.py` | | adds the Q-cal rows to the tables computed per experiment |
| `qcal_calib_gauges.py` | `qcal_calib_gauges.csv` | KGE of the Q-cal runs at their calibration gauges (Table S1) |

```bash
cd analysis                                        # copy of this folder on EVE
sbatch -J proc_main run_process_analyses.sh main
sbatch -J proc_eo --array=0-27 --mem-per-cpu=8G -t 0-02:00:00 run_process_analyses.sh eo
sbatch -J proc_eo_combine run_process_analyses.sh combine
sbatch -J proc_lowflow --cpus-per-task=8 --mem-per-cpu=4G run_process_analyses.sh lowflow
sbatch -J qcal_swap run_qcal_swap.sh               # final tables of the paper
python qcal_calib_gauges.py
```

Existing output folders are never replaced; every run writes into a new folder.

### 4. Europe-wide runs (`europe_2x2/`)

mHM at 0.0625° (morphology at 1/512°, forcing at 1 km) over Europe with the parameter sets of exp61 (PD-SM+Q (H)) and exp68 (PD-SM+ET+Q (E)) from the Rhine, each run with EMO-1 and HYPER-P precipitation (temperature and PET from EMO-1 in all runs), spin-up 2007–2017 and full run 2007–2022, with the discharge routed to 2,619 GRDC gauges.

| Script | Output | Content |
|---|---|---|
| `catchment_drivers.py` | `drivers/*.npz` | per gauge zone: precipitation of both products, snowfall fraction, temperature, PET, elevation (one pass for 2008–2022, one for 2007: `catchment_drivers.py 0 365 _2007`) |
| `analyse_full_allgauges.py` | `gauge_metrics_full.csv`, `REPORT_full.txt` | KGE and parts per gauge and run (gauges with at least 730 observed days), year-block bootstrap of ΔKGE, classes of the better product, combinations of the products, drivers, decision tree |

```bash
P=<conda env>/bin/python
nohup $P catchment_drivers.py > drivers.log 2>&1 < /dev/null &
nohup $P catchment_drivers.py 0 365 _2007 > drivers_2007.log 2>&1 < /dev/null &
nohup $P analyse_full_allgauges.py > analyse_full.log 2>&1 < /dev/null &     # after both passes
```

The output used for the paper is `saves_eo_forcings/europe_2x2/analysis_full_allgauges_20261204_v2/`.
