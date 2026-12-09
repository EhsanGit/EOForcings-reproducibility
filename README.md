# EOForcings: reproducing the figures and tables

This repository contains the code to reproduce the figures, tables and statistics of

> Modiri, E., Filippucci, P., Brocca, L., and Samaniego, L.: *Earth Observation Precipitation and Calibration Targets for Kilometre-Scale Hydrological Modelling*, EGU Earth Observation (submitted).

The study calibrates the mesoscale Hydrologic Model (mHM) at about 1 km in the Po, Rhine and Tugela basins with two precipitation forcings, HYPER-P (H) and the conventional product (E: EMO-1 in the Po and Rhine, CHIRPS in the Tugela). The calibrations target EO soil moisture (SM) and evapotranspiration (ET) patterns with two spatial objectives, SPAEF and the pattern dissimilarity (PD), without or with discharge (Q) in the objective, and are compared with uncalibrated runs (Default) and runs calibrated on discharge alone (Q-cal). Skill is the daily Kling–Gupta efficiency (KGE) and its components at 166 gauges in the Po, 368 in the Rhine and 22 in the Tugela, 2007–2022. A Europe-wide test runs two of the calibrated parameter sets with both precipitation products at 1,990 gauges.

The scripts start from the gauge-level scores and diagnostics of all runs. These are archived separately on Zenodo ([doi:10.5281/zenodo.25019195](https://doi.org/10.5281/zenodo.25019195)), together with the final parameter sets and the logs of the calibrations. The model simulations of the reference runs are listed in the 4DHydro Open Science Catalogue (https://4dhydro.eu/catalog/).

## Quick start

```bash
git clone https://github.com/EhsanGit/EOForcings-reproducibility.git
cd EOForcings-reproducibility
conda env create -f environment.yml
conda activate eofo
python download_data.py      # about 13 MB into data/
python run_all.py            # all figures and tables into output/
```

Each script can also be run on its own, for example `python scripts/fig03_kge_boxplots.py`. Figures are written to `output/figures/` (PNG at 300 dpi and PDF; Figs. S4 and S5 as PNG at 250 dpi) under the same file names as in the manuscript. Tables and numbers are written to `output/tables/`. A full `run_all.py` takes about two minutes.

## Contents

```
eofo/                shared helpers: paths, experiment design and run names, plotting style, maps
scripts/             one script per figure or table (list below)
build_data.py        builds the data package from the analysis output (run on EVE)
download_data.py     fetches the input data from Zenodo into data/
run_all.py           runs every script in order
pipeline/            the workflow that produced the scores (runs on the full simulations; see pipeline/README.md)
environment.yml      conda environment
```

### Run names

The scripts and data keep the experiment IDs; the manuscript names the runs by what they calibrate (Table 1 of the manuscript). x1, x2, x4 use HYPER-P (H); x5, x6, x8 use EMO-1 or CHIRPS (E).

| Run name | Experiments (H / E) |
|---|---|
| Default | exp30 / exp10 |
| Q-cal | qcalH / qcalE: exp23 (Rhine: exp40) / exp27 |
| SPAEF-SM, SPAEF-ET, SPAEF-SM+ET | exp31, exp32, exp34 / exp35, exp36, exp38 |
| SPAEF-SM+Q, SPAEF-ET+Q, SPAEF-SM+ET+Q | exp41, exp42, exp44 / exp45, exp46, exp48 |
| PD-SM, PD-ET, PD-SM+ET | exp51, exp52, exp54 / exp55, exp56, exp58 |
| PD-SM+Q, PD-ET+Q, PD-SM+ET+Q | exp61, exp62, exp64 / exp65, exp66, exp68 |

The Europe-wide runs use the parameter sets of PD-SM+Q (H) and PD-SM+ET+Q (E) calibrated in the Rhine (p61, p68).

### Figures and tables

| Script | Manuscript item | Output |
|---|---|---|
| `fig01_forcing_water_balance.py` | Fig. 1: precipitation of both forcings, bias ratio of the references, ΔKGE Q-cal (H) − Q-cal (E) | `fig01_forcing_water_balance` |
| `fig02_reference_runs.py` | Fig. 2: KGE, r and α of Default and Q-cal | `fig02_reference_runs` |
| `fig03_kge_boxplots.py` | Fig. 3: KGE of all runs by family and forcing | `fig03_kge_boxplots` |
| `fig04_objective_tradeoff_cost.py` | Fig. 4: PD − SPAEF trade-off, CPU time, DDS convergence | `fig04_objective_tradeoff_cost` |
| `figG1_europe_2x2_forcing_maps.py` | Fig. 5: better product over Europe and ΔKGE | `figG1_forcing_maps_full` |
| `figA1_study_area_precipitation.py` | Fig. A1: study basins and precipitation of both forcings | `figA1_study_area_precipitation` |
| `figB1_qonly_forcing_gauges.py` | Fig. B1: Q-cal (H) against Q-cal (E) per gauge | `figB1_qonly_forcing_gauges` |
| `figB2_forcing_effect_calibrated.py` | Fig. B2: H − E for the same objective and targets | `figB2_forcing_effect_calibrated` |
| `figB3_volumetric_error.py` | Fig. B3: volumetric error, H against E | `figB3_volumetric_error` |
| `figC1_eo_target_summary.py` | Fig. C1: median ΔKGE, flow-regime signatures and dominant KGE term of the EO-target runs | `figC1_eo_target_summary` |
| `figC2_delta_kge_vs_reference.py` | Fig. C2: ΔKGE of each EO-target run against its reference | `figC2_delta_kge_vs_reference` |
| `figC4_kge_component_change.py` | Fig. C3: change of r, α\*, β\* and the dominant component | `figC4_kge_component_change` |
| `figD1_pd_vs_spaef.py` | Fig. D1: PD − SPAEF for discharge and the EO targets | `figD1_pd_vs_spaef` |
| `figD2_eo_target_skill.py` | Fig. D2: SPAEF and anomaly correlation of SM and ET against the targets | `figD2_eo_target_skill` |
| `figD3_target_discharge_tradeoff.py` | Fig. D3: change in target agreement against change in discharge skill | `figD3_target_discharge_tradeoff` |
| `figE1_flow_regime.py` | Fig. E1: seasonal KGE and flow-regime signatures | `figE1_flow_regime` |
| `figE2_seasonal_kge_all.py` | Fig. E2: seasonal median KGE of every run | `figE2_seasonal_kge_all` |
| `figE3_delta_kge_maps.py` | Fig. E3: maps of ΔKGE for four key comparisons | `figE3_delta_kge_maps` |
| `figG2_europe_2x2_why.py` | Fig. F1: drivers of the better product over Europe | `figG2_why` |
| `figG3_europe_2x2_ensemble.py` | Fig. F2: single products and their combinations over Europe | `figG3_ensemble` |
| `figC3_delta_kge_cdf.py` | Fig. S1: distributions of ΔKGE against the reference | `figC3_delta_kge_cdf` |
| `figC5_component_medians.py` | Fig. S2: median KGE, r, α, β of every run | `figC5_component_medians` |
| `figF1_dds_convergence.py` | Fig. S3: DDS convergence of every calibration | `figF1_dds_convergence` |
| `figS4_S5_volumetric_error_maps.py` | Figs. S4, S5: maps of the volumetric error of Default and Q-cal | `figS4_volumetric_error_maps_default`, `figS5_volumetric_error_maps_qcal`, `volumetric_*.csv`, `forcing_pairs_kge_vs_volume_1km.csv` |
| `tab02_dkge_eo_targets.py` | Table 2: median ΔKGE of the EO-target runs | `tab02_dkge_eo_targets.tex/.csv` |
| `tab03_flow_regime.py` | Table 3: flow-regime signatures FHV, BLV, RB | `tab03_flow_regime.tex/.csv` |
| `tabE1_spatial_split.py` | Table E1: ΔKGE by region and river size | `tabE1_spatial_split.csv` |
| `stat_significance.py` | Wilcoxon tests with Benjamini–Hochberg adjustment and bootstrap intervals of all 150 contrasts (read by Figs. 1, 4, B1, B2, C2, D1 and Table 2) | `delta_kge_significance_1km.csv` |
| `stat_kge_component_change.py` | KGE component changes of the 150 contrasts (read by Figs. C1, C3, D3) | `kge_component_change_1km.csv` |
| `num_basins_text.py` | numbers in the text of Sects. 3.3–3.6 (dominant component, target agreement, ET volume, median KGE per target set, convergence) | `basins_text_numbers.txt` |
| `num_europe_2x2.py` | numbers in the text of Sect. 3.7 and Appendix F (shares, drivers, decision tree, combinations, checks) | `europe_2x2_numbers.txt` |

The two `stat_` scripts recompute tables that are also part of the data package and report whether they agree; the figures read the archived tables. Not produced by code in this repository:

- Table 1 describes the experiments and contains no results.
- Table S1 (calibration results of the Q-cal references) needs the simulated daily discharge; it is made by `pipeline/analysis/qcal_calib_gauges.py`.

The figure scripts are those used for the manuscript, with only the input and output paths changed. In Fig. 3 and the other figures, KGE below −1 is drawn at −1.

## Input data

`download_data.py` places the Zenodo files under `data/`. `data/README_data.md` describes every file and column.

| Folder | Content |
|---|---|
| `basins/` | daily KGE, r, α, β per gauge of all runs (2007–2022, ~1 km), significance and component tables of the 150 contrasts, seasonal KGE and flow-regime signatures, agreement with the EO targets, DDS traces and cost, precipitation of both forcings, gauge coordinates and basin masks |
| `europe/` | KGE and drivers per gauge of the Europe-wide runs, folds of the decision tree |
| `gis/` | basin-masked relief and river lines for the basin maps (HydroRIVERS, Natural Earth) |
| `calibration/` | final parameter sets, forward-run parameter namelists, DDS logs and calibration namelists (not used by the scripts) |

Contrasts between runs use paired gauges only. `build_data.py` documents how the package was assembled from the analysis output on EVE. It only needs to be run again if the analysis is redone.

The basin maps (Figs. A1, E3, S4, S5) use the layers in `data/gis/`; without them the maps are drawn without relief and rivers. The coastlines, lakes and borders come from Natural Earth through cartopy, which downloads them on first use. The decision tree of `num_europe_2x2.py` uses the archived cross-validation folds, because the folds made by scikit-learn's GroupKFold depend on the processor (it prints both). Figures were checked to be identical to those of the manuscript on macOS with the environment above; on other systems small differences in font rendering are possible (Helvetica falls back to Arial, Liberation Sans or DejaVu Sans).

## Citation

If you use this code, please cite the article and this repository ([doi:10.5281/zenodo.25022236](https://doi.org/10.5281/zenodo.25022236)); see `CITATION.cff`.

## Licence

Code: MIT (see `LICENSE`). Data on Zenodo: CC BY 4.0.
