"""Collect the derived data needed by the figure and table scripts, and the calibration
results of the study, into the layout expected under data/, ready to be archived on Zenodo.

The script only reads from the original locations and writes to --out (never into the
source trees). Four parts, each written to <out>/<part>/ and zipped to <out>/<part>.zip:

  basins       gauge-level skill scores of the basin study (Po, Rhine, Tugela; mHM at about
               1 km, daily discharge 2007-2022), flow-regime and seasonal scores, agreement
               with the EO targets, DDS traces and cost, precipitation of both forcings,
               gauge coordinates and the 1 km basin masks
  europe       gauge-level scores and catchment drivers of the Europe-wide runs (mHM at
               0.0625 deg, two parameter sets x two precipitation products, 1,990 GRDC gauges),
               and the cross-validation folds of the decision tree (made here; run on EVE to
               get the folds of the manuscript, see tree_folds())
  gis          basin-masked relief and river lines for the basin maps (cache of eofo/maps.py)
  calibration  for every calibration of the study: the final parameter set, the parameter
               namelist of the 1 km forward run, the DDS log and the calibration namelist
               (only on EVE, where the model output is stored)

Inputs (EVE):
    /data/4dhydro/data/processed/eo_forcings/saves_eo_forcings/
        analysis_qcal1km_20261204/           KGE, significance, components, flow regime,
                                             low flow, EO-target agreement, DDS (run_qcal_swap.sh)
        analysis_process_20261021/           precipitation, gauge coordinates, basin masks
        europe_2x2/analysis_full_allgauges_20261204_v2/gauge_metrics_full.csv
                                             (pipeline/europe_2x2/analyse_full_allgauges.py)
    /data/4dhydro/mhm_output/tier2/<exp>/<basin id>/[opt/]output_run0X_*/
        FinalParam.nml (FinalParam.out where the .nml was not kept), dds_results.out
    /data/4dhydro/mhm_output/tier2/<exp>/<basin id>/[opt/]exe_run0X_*/mhm.nml
    /data/4dhydro/mhm_output/tier2/<exp>/<basin id>/exe_run04_*/[full/]mhm_parameter.nml
    The basin and Europe tables can also be taken from a local copy of the save tree
    (--local-copy, folder names as in the analysis repository: analysis_qcal1km_20261204/,
    analysis_process_20261021/, europe_2x2_allgauges_20261204/). The map cache is copied from
    --gis (cache_<basin>.npz), or built there by eofo/maps.py if only the original layers exist.
Outputs:
    <out>/<part>/...        files in the layout of data/<part>/
    <out>/<part>.zip        the same, for upload to Zenodo
    <out>/<part>/inputs.txt source file of every output file, with its MD5 checksum
    <out>/calibration/calibration_index.csv  one row per calibration (what was found)
    Contact e-mail addresses in the namelists are removed; nothing else is changed.

Usage:
    python build_data.py --part basins europe gis [--local-copy DIR] [--gis DIR] [--out DIR]
    python build_data.py --part europe calibration       (on EVE)

Author: Ehsan Modiri - UFZ
Date: 2026-12-09
"""

import argparse
import glob
import hashlib
import re
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SAVES = '/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings'
TIER2 = '/data/4dhydro/mhm_output/tier2'
OUT = '/work/modiri/4dhydro/eofo_reproducibility_data'

# file -> folder in the save tree (EVE) and in a local copy
QCAL, PROC = 'analysis_qcal1km_20261204', 'analysis_process_20261021'
BASIN_FILES = {
    'kge_gauges_window_1km.csv': QCAL,
    'delta_kge_significance_1km.csv': QCAL,
    'kge_component_change_1km.csv': QCAL,
    'flow_regime_gauges_1km.csv': QCAL,
    'low_flow_gauges_1km.csv': QCAL,
    'eo_target_skill_1km.csv': QCAL,
    'eo_target_volume_1km.csv': QCAL,
    'dds_traces.csv': QCAL,
    'calibration_cost.csv': QCAL,
    'precip_basin_annual.csv': PROC,
    'precip_basin_monthly.csv': PROC,
    'precip_mean_annual_1km.npz': PROC,
    'gauge_coordinates.csv': PROC,
    'basin_masks_1km.npz': PROC,
}
EUROPE_FILES = {
    'gauge_metrics_full.csv': ('europe_2x2/analysis_full_allgauges_20261204_v2', 'europe_2x2_allgauges_20261204'),
}
BASIN_ID = {'po': '6348800', 'rhine': '6435060', 'tugela': '1160880'}

# Calibrations of the study. Q-cal: exp23 (HYPER-P) and exp27 (EMO-1/CHIRPS) at 1 km; the
# Rhine Q-cal (H) is exp40 (0.0625 deg), because the exp23 Rhine calibration is not finished.
# EO targets: exp31-exp68 (x1, x2, x4 HYPER-P; x5, x6, x8 EMO-1/CHIRPS).
CALIBRATIONS = [('exp23', 'po'), ('exp23', 'tugela'), ('exp40', 'rhine')]
CALIBRATIONS += [('exp27', b) for b in BASIN_ID]
CALIBRATIONS += [(f'exp{d}{k}', b) for d in (3, 4, 5, 6) for k in (1, 2, 4, 5, 6, 8) for b in BASIN_ID]


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


EMAIL = re.compile(r'[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}')


def copy(src, dst, log):
    """Copy src to dst; in namelists, contact e-mail addresses are removed."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    note = ''
    if dst.suffix == '.nml':
        text = Path(src).read_text(errors='replace')
        clean = EMAIL.sub('', text)
        dst.write_text(clean)
        note = ' (e-mail addresses removed)' if clean != text else ''
    else:
        shutil.copyfile(src, dst)
    log.append(f'{dst.relative_to(log.root.parent)}\t{md5(dst)}\t{src}{note}')


class Log(list):
    def __init__(self, root):
        super().__init__()
        self.root = root


def zip_part(out, part):
    folder = out / part
    with zipfile.ZipFile(out / f'{part}.zip', 'w', zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for f in sorted(folder.rglob('*')):
            if f.is_file():
                z.write(f, f.relative_to(out))
    print(f'{part}: {sum(1 for f in folder.rglob("*") if f.is_file())} files, '
          f'{(out / f"{part}.zip").stat().st_size / 1e6:.1f} MB zipped -> {out / part}.zip')


def build_tables(out, part, files, saves, local):
    log = Log(out / part)
    for name, folder in files.items():
        eve, loc = folder if isinstance(folder, tuple) else (folder, folder)
        src = Path(local) / loc / name if local else Path(saves) / eve / name
        if not src.exists():
            sys.exit(f'missing input {src}; nothing zipped for {part}')
        copy(src, out / part / name, log)
    return log


def tree_folds(out):
    """Fold of every river network in the grouped 5-fold cross-validation of the decision tree
    (sklearn GroupKFold, as in analyse_full_allgauges.py). GroupKFold orders the networks by
    their number of gauges with numpy's argsort, whose order of ties depends on the processor,
    so the folds are archived. The manuscript used the folds made on EVE (x86-64, AVX-512)."""
    import pandas as pd
    from sklearn.model_selection import GroupKFold
    d = pd.read_csv(out / 'europe' / 'gauge_metrics_full.csv')
    t = d[d.cls.isin(['HYPER-P', 'EMO-1'])].dropna(subset=['snow', 'aridity', 'elev', 'P_ratio_H_E', 'RC_E'])
    fold = {}
    for i, (_, test) in enumerate(GroupKFold(5).split(t, t.cls, t.root)):
        fold.update({int(r): i for r in set(t.root.iloc[test])})
    pd.DataFrame(sorted(fold.items()), columns=['root', 'fold']).to_csv(out / 'europe' / 'tree_cv_folds.csv', index=False)


def build_gis(out, gis):
    log = Log(out / 'gis')
    for basin in BASIN_ID:
        cache = Path(gis) / f'cache_{basin}.npz'
        if not cache.exists():
            # rebuild the cache with the map code from the original layers in --gis
            sys.path.insert(0, str(ROOT))
            from eofo import maps as M
            M.GIS_DIR = Path(gis)
            M.load_basin(basin, M.fit_extent(M.basin_bounds(basin), M.BOX_ASPECT))
        copy(cache, out / 'gis' / cache.name, log)
    return log


def first(patterns):
    for p in patterns:
        f = sorted(glob.glob(p))
        if f:
            return f[-1]
    return None


def build_calibration(out, tier2):
    log = Log(out / 'calibration')
    index = ['experiment,basin,basin_id,final_parameters,forward_parameters,dds_log,calibration_namelist']
    for exp, basin in CALIBRATIONS:
        bid = BASIN_ID[basin]
        base = f'{tier2}/{exp}/{bid}'
        found = {
            'FinalParam.nml': first([f'{base}/opt/output_run0*/FinalParam.nml', f'{base}/output_run0*/FinalParam.nml']),
            'FinalParam.out': first([f'{base}/opt/output_run0*/FinalParam.out', f'{base}/output_run0*/FinalParam.out']),
            'dds_results.out': first([f'{base}/opt/output_run0*/dds_results.out', f'{base}/output_run0*/dds_results.out']),
            'mhm_calibration.nml': first([f'{base}/opt/exe_run0*/mhm.nml']),
            'mhm_parameter_forward.nml': first([f'{base}/exe_run04_*/full/mhm_parameter.nml', f'{base}/exe_run04_*/mhm_parameter.nml']),
        }
        # the final parameter set: FinalParam.nml, or FinalParam.out where the .nml was not kept
        if found['FinalParam.nml']:
            found['FinalParam.out'] = None
        dst = out / 'calibration' / exp / basin
        for name, src in found.items():
            if src:
                copy(src, dst / name, log)
        final = 'FinalParam.nml' if found['FinalParam.nml'] else ('FinalParam.out' if found['FinalParam.out'] else '')
        index.append(','.join([exp, basin, bid, final, 'mhm_parameter_forward.nml' if found['mhm_parameter_forward.nml'] else '',
                               'dds_results.out' if found['dds_results.out'] else '',
                               'mhm_calibration.nml' if found['mhm_calibration.nml'] else '']))
        print(f'{exp} {basin}: ' + ', '.join(k for k, v in found.items() if v))
    (out / 'calibration' / 'calibration_index.csv').write_text('\n'.join(index) + '\n')
    return log


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--part', nargs='+', default=['basins', 'europe', 'gis'],
                        choices=['basins', 'europe', 'gis', 'calibration'])
    parser.add_argument('--saves', default=SAVES, help='save tree of the study on EVE')
    parser.add_argument('--local-copy', default=None, help='local copy of the save tree folders (instead of --saves)')
    parser.add_argument('--gis', default=str(ROOT / 'data' / 'gis'), help='folder with cache_<basin>.npz or the original layers')
    parser.add_argument('--tier2', default=TIER2, help='mHM output tree with the calibrations (EVE)')
    parser.add_argument('--out', default=OUT)
    args = parser.parse_args()

    out = Path(args.out).resolve()
    if str(out).startswith(('/data/4dhydro', '/gpfs1/data/4dhydro')) or 'saves_eo_alternative' in str(out):
        sys.exit('--out must not point into /data/4dhydro')
    for part in args.part:
        if (out / part).exists():
            sys.exit(f'{out / part} exists; choose another --out')
    for part in args.part:
        if part == 'basins':
            log = build_tables(out, part, BASIN_FILES, args.saves, args.local_copy)
        elif part == 'europe':
            log = build_tables(out, part, EUROPE_FILES, args.saves, args.local_copy)
            tree_folds(out)
            log.append(f'europe/tree_cv_folds.csv\t{md5(out / "europe" / "tree_cv_folds.csv")}\tbuild_data.py (GroupKFold on this machine)')
        elif part == 'gis':
            log = build_gis(out, args.gis)
        else:
            log = build_calibration(out, args.tier2)
        (out / part / 'inputs.txt').write_text('# file\tmd5\tsource\n' + '\n'.join(log) + '\n')
        zip_part(out, part)


if __name__ == '__main__':
    main()
