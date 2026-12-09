"""Numbers of the basin study given in the text of the Results (Sects. 3.3 to 3.6) that are
not printed in a figure or table: the dominant KGE component over the 72 comparisons with
the references, the agreement with the EO targets (SPAEF and anomaly correlation r_a, PD
against SPAEF, r_a against the change in discharge skill), the volume of the simulated ET,
the median KGE per target set, and the convergence of the DDS calibrations.

Inputs:  data/basins/kge_gauges_window_1km.csv, kge_component_change_1km.csv,
         eo_target_skill_1km.csv, eo_target_volume_1km.csv, calibration_cost.csv, dds_traces.csv
Outputs: output/tables/basins_text_numbers.txt (also printed)

Author: Ehsan Modiri - UFZ
Date: 2026-12-09
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from eofo import common as C
from eofo.paths import TABLE_DIR

lines = []


def say(text=''):
    print(text)
    lines.append(text)


g = C.load_gauges()
comp = C.load_proc('kge_component_change_1km.csv')
eo = C.load_proc('eo_target_skill_1km.csv').set_index(['experiment', 'basin', 'variable'])
vol = C.load_proc('eo_target_volume_1km.csv').set_index(['experiment', 'basin'])
runs = C.calibrated()
VARS = {'SM': ['sm'], 'ET': ['et'], 'SM+ET': ['sm', 'et']}

say('== Dominant KGE component over the 72 comparisons with the references (Sect. 3.3)')
ref = comp[comp.family == 'reference']
say(', '.join(f'{k}: {v}' for k, v in ref.dominant.value_counts().items())
    + f'; basins where beta dominates: {", ".join(sorted(set(ref[ref.dominant == "beta"].basin)))}')

say('\n== Agreement with the EO targets (Sect. 3.4)')
pairs = [(f'exp{pd_}{d}', f'exp{sp}{d}') for pd_, sp in ((5, 3), (6, 4)) for d in (1, 2, 4, 5, 6, 8)]
for var, lab in (('sm', 'SM'), ('et', 'ET')):
    dsp = np.array([eo.loc[(a, b, var)].spaef_median - eo.loc[(s, b, var)].spaef_median for a, s in pairs for b in C.BASINS])
    say(f'{lab} SPAEF, PD lower than SPAEF in {(dsp < 0).sum()} of {len(dsp)} pairs, '
        f'by {-dsp[dsp < 0].max():.2f} to {-dsp.min():.2f}')
for var, lab in (('sm', 'SM'), ('et', 'ET')):
    sel = [(a, s, b) for a, s in pairs for b in C.BASINS if var in VARS[C.DESIGN[a][2].replace('+Q', '')]]
    dra = np.array([eo.loc[(a, b, var)].r_anom_cell_median - eo.loc[(s, b, var)].r_anom_cell_median for a, s, b in sel])
    say(f'{lab} r_a, PD lower than SPAEF in {(dra < 0).sum()} of {len(dra)} comparisons')
for var in ('sm', 'et'):
    sp = eo.xs(var, level='variable')
    sp = sp[sp.index.get_level_values(0).isin(C.REFERENCES + runs)]
    say(f'{var.upper()}: SPAEF {sp.spaef_median.min():.2f} to {sp.spaef_median.max():.2f}, '
        f'median r_a {sp.r_anom_cell_median.min():.2f} to {sp.r_anom_cell_median.max():.2f} (all runs and basins)')
for b in C.BASINS:
    say(f'SPAEF-SM (H), SM SPAEF in the {C.BASIN_LABEL[b]}: Default {eo.loc[("exp30", b, "sm")].spaef_median:.2f} -> '
        f'{eo.loc[("exp31", b, "sm")].spaef_median:.3f}')

dkge = comp.set_index(['experiment', 'reference', 'basin']).median_dkge
rows = []
for e in runs:
    group, forcing, targets, obj = C.DESIGN[e]
    r = C.reference_of(e)
    for b in C.BASINS:
        vs = VARS[targets.replace('+Q', '')]
        rows.append(dict(exp=e, basin=b, obj=obj, withq=group == 'with Q', vars=vs, dk=dkge.loc[(e, r, b)],
                         dra=np.mean([eo.loc[(e, b, v)].r_anom_cell_median - eo.loc[(r, b, v)].r_anom_cell_median for v in vs]),
                         **{f'dra_{v}': eo.loc[(e, b, v)].r_anom_cell_median - eo.loc[(r, b, v)].r_anom_cell_median for v in vs}))
for obj in ('SPAEF', 'PD'):
    for withq in (False, True):
        v = [x['dra'] for x in rows if x['obj'] == obj and x['withq'] == withq]
        say(f'median change in r_a against the reference, {obj} {"with" if withq else "without"} Q: {np.median(v):+.2f}')
for var, lab in (('et', 'MODIS ET'), ('sm', 'SMAP SM')):
    sel = [x for x in rows if var in x['vars']]
    up = [x for x in sel if x[f'dra_{var}'] > 0]
    say(f'r_a with the {lab} target rises in {len(up)} of {len(sel)} cases; discharge KGE not lower than the reference '
        f'by more than 0.10 in {sum(x["dk"] >= -C.TOLERANCE for x in up)}, higher in {sum(x["dk"] > 0 for x in up)}'
        + (f'; without Q, SM gains with higher KGE: {sum(x["dk"] > 0 for x in up if not x["withq"])}' if var == 'sm' else ''))

say('\n== Volume of the simulated ET against the target, 2007-2021 (PBIAS of the basin mean, %)')
for forcing, lab in (('EO', 'HYPER-P'), ('EMO/CHIRPS', 'EMO-1/CHIRPS')):
    exps = [e for e in C.REFERENCES + runs if C.DESIGN[e][1] == forcing]
    eu = vol.loc[[(e, b) for e in exps for b in ('po', 'rhine')]].pbias_basin
    tu = vol.loc[[(e, 'tugela') for e in exps]].pbias_basin
    say(f'{lab}: Po and Rhine {eu.min():+.0f} to {eu.max():+.0f}; Tugela {tu.min():+.0f} to {tu.max():+.0f}')
say(f'Q-cal (E): Po {vol.loc[("qcalE", "po")].pbias_basin:+.0f}, Rhine {vol.loc[("qcalE", "rhine")].pbias_basin:+.0f}')

say('\n== Median daily KGE per target set, median over the four runs (two forcings, two objectives) (Sect. 3.5)')
for withq in (True, False):
    for tg in ('SM', 'ET', 'SM+ET'):
        exps = [e for e in runs if C.DESIGN[e][2].replace('+Q', '') == tg and (C.DESIGN[e][0] == 'with Q') == withq]
        med = [g[(g.basin == b) & g.experiment.isin(exps)].groupby('experiment').kge.median().median() for b in C.BASINS]
        say(f'{"with" if withq else "without"} Q, {tg:5s}: ' + ', '.join(f'{C.BASIN_LABEL[b]} {m:.2f}' for b, m in zip(C.BASINS, med)))

say('\n== DDS convergence of the EO-target calibrations with a complete iteration record (Sect. 3.6)')
_, cost = C.load_convergence()
c = cost[cost.experiment.isin(runs)].copy()
c['withq'] = [C.DESIGN[e][0] == 'with Q' for e in c.experiment]
say(f'n {len(c)}; median iterations to 90 % of the total improvement {c.iter_90.median():.0f}, to 95 % {c.iter_95.median():.0f}')
for withq in (True, False):
    m = c[c.withq == withq].groupby('basin').iter_95.median()
    say(f'{"with" if withq else "without"} Q, median it95 per basin: ' + ', '.join(f'{C.BASIN_LABEL[b]} {v:.0f}' for b, v in m.items()))

(TABLE_DIR / 'basins_text_numbers.txt').write_text('\n'.join(lines) + '\n')
print(f'-> {TABLE_DIR / "basins_text_numbers.txt"}')
