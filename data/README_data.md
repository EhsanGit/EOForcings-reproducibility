# Derived data for: Earth Observation Precipitation and Calibration Targets for Kilometre-Scale Hydrological Modelling

This data set contains the derived data needed to reproduce the figures, tables and statistics of

> Modiri, E., Filippucci, P., Brocca, L., and Samaniego, L.: *Earth Observation Precipitation and Calibration Targets for Kilometre-Scale Hydrological Modelling*, submitted to EGU Earth Observation.

The study calibrates the mesoscale Hydrologic Model (mHM) at about 1 km (0.015625°) in the Po, Rhine and Tugela basins with two precipitation forcings, HYPER-P (H) and EMO-1 in the Po and Rhine or CHIRPS in the Tugela (E), against EO soil moisture (SM, SMAP-derived 1 km) and evapotranspiration (ET, MODIS-Terra) with two spatial objectives (SPAEF and the pattern dissimilarity PD), without or with discharge (Q) in the objective. It then tests the two forcings over Europe with two of the calibrated parameter sets. The code that uses these files is in the repository EOForcings-reproducibility (`download_data.py` places them under `data/`).

Licence: CC BY 4.0. Author: Ehsan Modiri, Helmholtz Centre for Environmental Research - UFZ (ORCID 0000-0002-4432-0343).

## Contents

| File | Content | Size (zipped) |
|---|---|---|
| `basins.zip` | gauge-level skill scores and diagnostics of the basin study → `data/basins/` | 6.5 MB |
| `europe.zip` | gauge-level scores and drivers of the Europe-wide runs → `data/europe/` | 1.4 MB |
| `gis.zip` | basin-masked relief and river lines for the basin maps → `data/gis/` | 3.4 MB |
| `calibration.zip` | final parameter sets, forward-run parameter namelists, DDS logs and calibration namelists of all calibrations → `data/calibration/` | 2.1 MB |
| `README_data.md` | this file | |

Each folder holds an `inputs.txt` with the original file behind every file and its MD5 checksum. The files were collected with `build_data.py` of the code repository.

## Run names and experiment IDs

The files keep the experiment IDs of the model runs; the manuscript names the runs by what they calibrate (Table 1 of the manuscript).

| ID | Run name | Forcing |
|---|---|---|
| exp30 / exp10 | Default (H) / Default (E): uncalibrated | H / E |
| qcalH / qcalE | Q-cal (H) / Q-cal (E): calibrated on discharge alone | H / E |
| exp31, exp32, exp34 / exp35, exp36, exp38 | SPAEF-SM, SPAEF-ET, SPAEF-SM+ET | H / E |
| exp41, exp42, exp44 / exp45, exp46, exp48 | SPAEF-SM+Q, SPAEF-ET+Q, SPAEF-SM+ET+Q | H / E |
| exp51, exp52, exp54 / exp55, exp56, exp58 | PD-SM, PD-ET, PD-SM+ET | H / E |
| exp61, exp62, exp64 / exp65, exp66, exp68 | PD-SM+Q, PD-ET+Q, PD-SM+ET+Q | H / E |

`qcalH` is the calibration exp23 (1 km, 2016-01-15 to 2021-12-15) in the Po and Tugela and exp40 (0.0625°, 2012–2022) in the Rhine, where the 1 km calibration was not finished; `qcalE` is exp27 (1 km, 2016-01-15 to 2021-12-15). The column `src` gives the experiment behind each `qcalH`/`qcalE` row. exp21 (discharge calibration with E at 0.0625°, run at 1 km) and exp40 also appear under their own IDs in `kge_gauges_window_1km.csv`; they are the Q-cal runs calibrated over longer periods mentioned in the text. Basins: `po`, `rhine`, `tugela`. In `kge_gauges_window_1km.csv` the columns `group`, `forcing` (`EO` = HYPER-P, `EMO/CHIRPS`), `targets` and `objective` repeat this design.

## basins/

All discharge scores are daily, over the common window 2007-01-01 to 2022-12-31, at the gauges evaluated in each basin (166 in the Po, 368 in the Rhine, 22 in the Tugela), after the gauge-to-cell matching of the 4DHydro benchmarking workflow (`pipeline/benchmarking/` of the code repository). KGE follows Gupta et al. (2009): r (correlation), α (ratio of standard deviations, `kge_alpha`), β (ratio of means, `kge_beta`). `station` is the gauge identifier of the benchmarking (GRDC number or the provider's identifier).

| File | Columns |
|---|---|
| `kge_gauges_window_1km.csv` | one row per experiment, basin and gauge: `kge`, `kge_r`, `kge_alpha`, `kge_beta`; `source` (benchmarking tree), `src` (experiment behind a Q-cal label), design columns |
| `delta_kge_significance_1km.csv` | the 150 paired contrasts of the paper (`family`: `reference` = EO-target run − its reference; `forcing` = H − E of Default and Q-cal; `objective` = PD − SPAEF; `forcing_cal` = H − E with the same objective and targets), per basin: `n_gauges`, `median_dkge` with the 95 % bootstrap interval (`_lo`, `_hi`; gauges resampled within the basin, 2000 resamples, seed 20261020), `win_rate` (share of gauges with ΔKGE > 0) with its interval, two-sided Wilcoxon signed-rank `wilcoxon_p`, `p_bh` (Benjamini–Hochberg over all 150 tests; used in the paper), `p_bh_family` (within each family), `robust` (p_bh < 0.05 and the interval excludes 0), `provisional` (unused, always False), `n_boot`, `seed` |
| `kge_component_change_1km.csv` | the same 150 contrasts: `median_dkge`; shares of gauges `better`, `same`, `worse` (ΔKGE > 0.10, within ±0.10, < −0.10); median paired change of r, α, β (`median_dr`, `median_dalpha`, `median_dbeta`) and of α\* = exp(−\|ln α\|), β\* = exp(−\|ln β\|) (`median_dalpha_star`, `median_dbeta_star`); median change of each component's squared distance to the ideal point, `median_c_k` = (x_ref − 1)² − (x_run − 1)² (positive: closer to 1 in the run); `share_r`, `share_alpha`, `share_beta`: share of gauges where that component has the largest \|c_k\|; `dominant`: the component with the largest share |
| `flow_regime_gauges_1km.csv` | per experiment, basin and gauge: KGE and components over all days (`kge`, `kge_r`, `kge_alpha`, `kge_beta`) and by season (`kge_djf`, `r_djf`, `alpha_djf`, `beta_djf`, and `_mam`, `_jja`, `_son`); flow duration curve signatures (Yilmaz et al., 2008) in %: `fhv` (high-flow volume, top 2 %), `fms` (slope of the mid-segment, exceedance 0.2–0.7, log space), `flv` (low-flow segment in log space, not used in the paper); Richards–Baker flashiness of the observed and simulated flow (`rb_obs`, `rb_sim`; the paper's RB = 100 (rb_sim / rb_obs − 1)); mean observed and simulated discharge (`q_obs`, `q_sim`, m³ s⁻¹); `n_days` |
| `low_flow_gauges_1km.csv` | per experiment, basin and gauge: `blv` (bias of the low-flow volume, flows with exceedance probability ≥ 0.7, linear, %; BLV in the paper), `q95`, `q05` (ratio of simulated to observed flow exceeded 95 % and 5 % of the time), `bjja`, `bdjf` (volume bias in JJA and DJF, %) |
| `eo_target_skill_1km.csv` | agreement of the simulated monthly SM and ET with the calibration targets, per experiment, basin and `variable` (`sm`, `et`), over the target months inside the forward runs (`first`, `last`, `n_months`; SM 2016-01 to 2022-09, ET 2007-01 to 2021-12): SPAEF median and mean over the months and its parts (`spaef_r`, `spaef_cv`, `spaef_hist`), temporal correlation of the basin means (`r_basin`), median cell-wise temporal correlation (`r_cell_median`) and median cell-wise anomaly correlation (`r_anom_cell_median`, r_a in the paper) |
| `eo_target_volume_1km.csv` | volume of the simulated ET against the ET target, 2007–2021, per experiment and basin: `pbias_basin` (%, basin mean), `abs_pbias_cell_median` (median cell-wise \|PBIAS\|, %), `et_sim_mm_yr`, `et_obs_mm_yr` |
| `dds_traces.csv` | best objective function value `of` after each DDS `iteration` (0–499) of every calibration with a surviving log |
| `calibration_cost.csv` | per calibration: `run`, `resolution`, `n_iter`, objective at the start and end (`of_start`, `of_end`), first iteration reaching 90, 95 and 99 % of the total improvement (`iter_90`, `iter_95`, `iter_99`), wall time and CPU time in hours (`wall_h`, `cpu_h`, from the job logs), `n_cpu`, `cpu_efficiency`, number of calibration gauges `n_gauges`, mHM `opti_function` (9: discharge; 64–69: SPAEF objectives; 11, 70–74: PD objectives) |
| `precip_basin_annual.csv` | basin-mean annual precipitation `p_mm` (mm) per `basin`, `forcing` (`EO` = HYPER-P, `conv` = EMO-1 or CHIRPS) and `year` (2007–2022), as read by mHM on the 1 km grid |
| `precip_basin_monthly.csv` | the same, mean of each calendar `month` over 2007–2022 (mm per month) |
| `precip_mean_annual_1km.npz` | mean annual precipitation 2007–2022 (mm) on the 1 km grid: arrays `<basin>_eo`, `<basin>_conv` (rows north to south, on the grid of `basin_masks_1km.npz`) |
| `gauge_coordinates.csv` | `basin`, `station`, `name`, `lat`, `lon` (WGS84, after the gauge-to-cell matching), `area` (km², where known), `average` (mean observed discharge, m³ s⁻¹) |
| `basin_masks_1km.npz` | 1 km model masks: `<basin>_lat`, `<basin>_lon` (cell centres, degrees), `<basin>_mask` (1 inside the basin) |

Some DDS logs and job records of the calibrations did not survive a failure of the computing cluster in September 2026; `dds_traces.csv` and `calibration_cost.csv` contain what was kept.

## europe/

`gauge_metrics_full.csv`: one row per GRDC gauge with at least 730 observed days in 2007–2022 (1,990 gauges), from the Europe-wide mHM runs at 0.0625° (forcing at 1 km, 2007–2022 after a spin-up over 2007–2017). Two parameter sets, each run with both precipitation products (temperature and PET are the same in all runs): `p61` = PD-SM+Q (H), calibrated with HYPER-P in the Rhine (exp61); `p68` = PD-SM+ET+Q (E), calibrated with EMO-1 in the Rhine (exp68). Runs: `p61_emo`, `p61_hyperp`, `p68_emo`, `p68_hyperp`, and `p61_ens`, `p68_ens` (daily mean of the two simulations of a parameter set).

| Columns | Content |
|---|---|
| `grdc_no`, `lat`, `lon`, `area` | GRDC number, coordinates, catchment area (km², GRDC) |
| `k`, `root`, `headwater`, `nested` | index of the gauge in the model, index of the most downstream gauge of its river network (used to group gauges by network), no gauge upstream, another gauge downstream |
| `nobs` | observed days in 2007–2022 |
| `kge_<run>`, `r_<run>`, `beta_<run>`, `alpha_<run>` | daily KGE and components, 2007–2022 |
| `pbias_<run>` | percent bias, 100 (β − 1) |
| `q95_<run>`, `q10_<run>` | ratio of the simulated to the observed 95th and 10th percentile of daily flow |
| `kgecal_<run>`, `kgeval_<run>` | KGE in 2007–2014 and in 2015–2022 (empty with fewer than 366 observed days) |
| `dkge_p61`, `dkge_p68` | ΔKGE = KGE(HYPER-P) − KGE(EMO-1) under each parameter set |
| `dlo_p61`, `dhi_p61`, `dlo_p68`, `dhi_p68` | 5th and 95th percentile of ΔKGE from a year-block bootstrap (500 resamples of the 16 years) |
| `cls` | better product: `HYPER-P` or `EMO-1` (interval excludes 0 with the same sign under both sets), `no clear difference` (interval includes 0 under both), `opposite by parameters`, `one parameter set only` |
| `zone_area` | area between the gauge and the gauges upstream (km²) |
| `band`, `size` | latitude band and catchment size class |
| `P_E`, `P_H` | catchment precipitation of EMO-1 and HYPER-P, 2007–2022 (mm yr⁻¹) |
| `snow_E`, `snow_H`, `snow` | snowfall fraction: share of precipitation on days with a mean EMO-1 temperature below 0 °C, per product and their mean |
| `T`, `PET`, `aridity` | mean temperature (°C), potential evapotranspiration (EMO-1, Hargreaves–Samani, mm yr⁻¹), PET over the mean precipitation of both products |
| `elev`, `frac_above_1000m` | mean elevation (m) and share of the catchment above 1000 m |
| `area_tree_km2` | catchment area from the model river network (km²) |
| `P_ratio_H_E` | P_H / P_E |
| `Qobs_mm`, `RC_E`, `RC_H` | mean observed runoff (mm yr⁻¹) and runoff coefficient with each product (Qobs_mm / P) |
| `snow_cl`, `arid_cl`, `rcE_cl` | classes of snowfall fraction, aridity and RC_E |

`tree_cv_folds.csv`: fold (0–4) of each river network (`root`) in the grouped five-fold cross-validation of the decision tree. The folds are made by scikit-learn's GroupKFold, which sorts the networks by their number of gauges; the order of networks with the same number of gauges depends on the processor, so the folds used for the manuscript are archived here.

## gis/

`cache_po.npz`, `cache_rhine.npz`, `cache_tugela.npz`: background layers of the basin maps (Figs. A1, E3, S4, S5): `dem`, `lon`, `lat` (elevation in m at 1/256°, masked to the 1 km basin mask), `rings` (basin outline from the 1 km mask), `main`, `trib` (main river and main tributaries inside the basin, from HydroRIVERS v1.0, Lehner and Grill, 2013, https://www.hydrosheds.org), `outside` (rivers outside the basin, Natural Earth 10 m, public domain). Arrays of line coordinates are stored as object arrays (`numpy.load(..., allow_pickle=True)`). The elevation is a coarsened, basin-masked derivative of the 1/512° DEM of the mHM set-up (EU-HICAM morphology), which is built from openly available elevation data; it is included only as a map background and redistributed with attribution. HydroRIVERS is subject to the HydroSHEDS licence, which requires attribution (https://www.hydrosheds.org/terms-of-use). The code draws the maps without relief and rivers if this folder is missing.

## calibration/

One folder per calibration, `<experiment>/<basin>/`, for the Q-cal references (exp23 Po and Tugela, exp27, exp40 Rhine) and all 72 EO-target calibrations (exp31–exp68). DDS with 500 iterations; mHM 5.11.3-dev0 with the SPAEF and PD objectives.

| File | Content |
|---|---|
| `FinalParam.nml` | final parameter set of the calibration (mHM namelist); `FinalParam.out` (the same values in table form, with the objective) where the namelist was not kept |
| `mhm_parameter_forward.nml` | parameter namelist of the 1 km forward run 2007–2022 used in the paper (same values as the final parameter set) |
| `dds_results.out` | DDS log: iteration, best objective so far, and the parameter values |
| `mhm_calibration.nml` | mHM namelist of the calibration (objective function, evaluation period, gauges, warm-up); contact e-mail addresses removed |

`calibration_index.csv` lists which files exist for each calibration. Not available: the forward-run parameter namelist of exp32; the DDS log of exp44 and exp45 in the Po, exp46 and exp51 in the Rhine, exp51 in the Tugela and exp58 in the Po; the calibration namelist of exp44 in the Tugela, exp48 in the Rhine and exp55. The Europe-wide parameter sets are exp61 and exp68 in the Rhine.

## Not included

The model simulations and the forcing and target data sets are not part of this data set. The reference runs (Default and Q-cal) are listed in the 4DHydro Open Science Catalogue (https://4dhydro.eu/catalog/); the forcing and target data are available from their providers (see the Code and Data Availability of the article). Discharge observations come from the Global Runoff Data Centre and national and regional agencies and are not redistributed; the files contain only scores and statistics derived from them.

## References

Gupta, H. V., Kling, H., Yilmaz, K. K., and Martinez, G. F.: Decomposition of the mean squared error and NSE performance criteria: Implications for improving hydrological modelling, J. Hydrol., 377, 80–91, 2009.

Lehner, B. and Grill, G.: Global river hydrography and network routing: baseline data and new approaches to study the world's large river systems, Hydrol. Process., 27, 2171–2186, 2013.

Yilmaz, K. K., Gupta, H. V., and Wagener, T.: A process-based diagnostic approach to model evaluation: Application to the NWS distributed hydrologic model, Water Resour. Res., 44, W09417, 2008.
