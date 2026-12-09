"""Numbers of the Europe-wide test of the two forcings given in the text (Sect. 3.7, the
Europe paragraphs of the Discussion and Appendix F), computed from the gauge-level table of
the Europe 2x2 runs: shares of the better product, regional shares, the gauges with at least
60 % observed days, the drivers (precipitation ratio, runoff coefficient, snowfall fraction),
the KGE component with the largest gain, the decision tree, the combinations of the two
products, and the checks of Appendix F (short records, Rhine network, choice of parameter set).

Parameter sets: p61 = PD-SM+Q (H), calibrated with HYPER-P (exp61, Rhine);
                p68 = PD-SM+ET+Q (E), calibrated with EMO-1 (exp68, Rhine).
dKGE = KGE(HYPER-P) - KGE(EMO-1). The class of each gauge (cls) comes from the year-block
bootstrap of pipeline/europe_2x2/analyse_full_allgauges.py: a product is better only if the
90 % interval of dKGE excludes zero with the same sign under both parameter sets.

The decision tree is cross-validated in five folds grouped by river network (sklearn
GroupKFold). GroupKFold sorts the networks by their number of gauges, and numpy's sort orders
ties differently on different processors, so the folds of the manuscript (made on EVE, x86-64)
are archived in tree_cv_folds.csv and used here; the result with GroupKFold on the machine
running this script is printed for comparison.

Inputs:  data/europe/gauge_metrics_full.csv, data/europe/tree_cv_folds.csv
Outputs: output/tables/europe_2x2_numbers.txt (also printed)

Author: Ehsan Modiri - UFZ
Date: 2026-12-09
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold, PredefinedSplit, cross_val_score
from sklearn.tree import DecisionTreeClassifier

from eofo.paths import TABLE_DIR, data_file

DAYS = (pd.Timestamp('2022-12-31') - pd.Timestamp('2007-01-01')).days + 1   # 5,844 days
RHINE_OUTLET = 6435060                                                     # GRDC Lobith
lines = []


def say(text=''):
    print(text)
    lines.append(text)


def pct(v):
    return f'{100 * v:.0f} %'


d = pd.read_csv(data_file('europe', 'gauge_metrics_full.csv'))
d['dmean'] = (d.dkge_p61 + d.dkge_p68) / 2
cls = d.cls.value_counts(normalize=True)
say(f'Gauges evaluated (>= 730 observed days 2007-2022): {len(d)}')

say('\n== Better product under both parameter sets (Fig. 5a)')
for c in ('HYPER-P', 'EMO-1', 'no clear difference', 'one parameter set only', 'opposite by parameters'):
    say(f'{c:24s} {pct(cls.get(c, 0)):>5s}  ({(d.cls == c).sum()} gauges)')

say('\n== By latitude band: shares of gauges where HYPER-P / EMO-1 is better')
band = pd.cut(d.lat, [30, 42, 46, 50, 55, 60, 65, 75], labels=['<42', '42-46', '46-50', '50-55', '55-60', '60-65', '>65'])
for b, s in d.groupby(band, observed=True):
    say(f'{b:6s} n {len(s):4d}  HYPER-P {pct((s.cls == "HYPER-P").mean()):>5s}  EMO-1 {pct((s.cls == "EMO-1").mean()):>5s}')

say('\n== Gauges with observations on at least 60 % of the days (median KGE, parameter set p68)')
g60 = d[d.nobs >= 0.6 * DAYS]
say(f'n {len(g60)}; EMO-1 {d.kge_p68_emo.median():.2f} (all) -> {g60.kge_p68_emo.median():.2f}; '
    f'HYPER-P {d.kge_p68_hyperp.median():.2f} (all) -> {g60.kge_p68_hyperp.median():.2f}')

say('\n== How much and home advantage')
for c in ('HYPER-P', 'EMO-1'):
    s = d[d.cls == c]
    say(f'{c}: median advantage |dKGE| (mean of both sets) {s.dmean.abs().median():.2f}')
say(f'median dKGE over all gauges (mean of both sets) {d.dmean.median():+.2f}'.replace('-0.00', '0.00'))
say(f'median dKGE under p61 {d.dkge_p61.median():+.3f}, under p68 {d.dkge_p68.median():+.3f}')
say(f'same sign of dKGE under both sets: {pct((np.sign(d.dkge_p61) == np.sign(d.dkge_p68)).mean())}')

say('\n== Drivers (Fig. F1)')
ok = d.dropna(subset=['P_ratio_H_E', 'RC_E'])
say(f'catchment precipitation HYPER-P / EMO-1: median {ok.P_ratio_H_E.median():.2f}')
say(f'runoff coefficient with EMO-1 at the gauges where HYPER-P is better: median {ok[ok.cls == "HYPER-P"].RC_E.median():.2f}')
say(f'observed discharge above the EMO-1 precipitation (RC_E > 1): {pct((ok.RC_E > 1).mean())} of the gauges')
snow = pd.cut(d.snow, [-0.01, 0.05, 0.15, 0.3, 1], labels=['< 5 %', '5-15 %', '15-30 %', '> 30 %'])
for c, s in d.groupby(snow, observed=True):
    say(f'snowfall fraction {c:8s} n {len(s):4d}  HYPER-P better {pct((s.cls == "HYPER-P").mean()):>5s}  EMO-1 better {pct((s.cls == "EMO-1").mean()):>5s}')

say('\n== KGE component with the largest gain of the better product')
w = d[d.cls.isin(['HYPER-P', 'EMO-1'])]
sg = np.where(w.cls == 'HYPER-P', 1, -1)
for p in ('p61', 'p68'):
    gain = pd.DataFrame({
        'bias ratio (beta)': sg * (abs(w[f'beta_{p}_emo'] - 1) - abs(w[f'beta_{p}_hyperp'] - 1)),
        'variability (alpha)': sg * (abs(w[f'alpha_{p}_emo'] - 1) - abs(w[f'alpha_{p}_hyperp'] - 1)),
        'correlation (r)': sg * (w[f'r_{p}_hyperp'] - w[f'r_{p}_emo'])})
    say(f'{p}: ' + ', '.join(f'{k} {pct(v)}' for k, v in gain.idxmax(axis=1).value_counts(normalize=True).items()))

say('\n== Decision tree for the better product (1 = HYPER-P), grouped 5-fold cross-validation by river network')
t = d[d.cls.isin(['HYPER-P', 'EMO-1'])].dropna(subset=['snow', 'aridity', 'elev', 'P_ratio_H_E', 'RC_E'])
X = t[['snow', 'aridity', 'elev', 'lat', 'P_ratio_H_E', 'RC_E']].assign(log_area=np.log10(t.area))
y = (t.cls == 'HYPER-P').astype(int)


folds = pd.read_csv(data_file('europe', 'tree_cv_folds.csv')).set_index('root').fold
archived = PredefinedSplit(t.root.map(folds).to_numpy())


def cv(cols, split):
    model = DecisionTreeClassifier(max_depth=3, min_samples_leaf=40, random_state=0)
    groups = t.root if isinstance(split, GroupKFold) else None
    return cross_val_score(model, X[cols], y, groups=groups, cv=split).mean()


no_rc = [c for c in X.columns if c != 'RC_E']
say(f'n {len(t)}; accuracy {cv(list(X.columns), archived):.2f}; without the runoff coefficient '
    f'{cv(no_rc, archived):.2f}; always the more frequent winner {max(y.mean(), 1 - y.mean()):.2f}')
say(f'(GroupKFold on this machine: {cv(list(X.columns), GroupKFold(5)):.2f} and {cv(no_rc, GroupKFold(5)):.2f})')
tree = DecisionTreeClassifier(max_depth=3, min_samples_leaf=40, random_state=0).fit(X, y)
used = [X.columns[i] for i in sorted(set(tree.tree_.feature[tree.tree_.feature >= 0]))]
say(f'variables used by the tree fitted to all gauges: {", ".join(used)}')

say('\n== Combinations of the two products, median KGE 2015-2022 (Fig. F2)')
lat, lon = np.deg2rad(d.lat.values), np.deg2rad(d.lon.values)
xyz = np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
dist = 1 - xyz @ xyz.T
best_single = {}
for p in ('p61', 'p68'):
    e, h, m = d[f'kgeval_{p}_emo'], d[f'kgeval_{p}_hyperp'], d[f'kgeval_{p}_ens']
    ok = (e.notna() & h.notna() & m.notna() & d[f'kgecal_{p}_emo'].notna() & d[f'kgecal_{p}_hyperp'].notna()).values
    pick_t = np.where(d[f'kgecal_{p}_hyperp'] > d[f'kgecal_{p}_emo'], h, e)
    better_h = (d[f'dkge_{p}'] > 0).values
    pick_n = np.empty(len(d))
    for i in range(len(d)):
        dd = dist[i].copy()
        dd[d.root.values == d.root.values[i]] = np.inf
        pick_n[i] = h.iloc[i] if better_h[np.argsort(dd)[:10]].mean() > 0.5 else e.iloc[i]
    med = {k: np.median(np.asarray(v)[ok]) for k, v in (('EMO-1', e), ('HYPER-P', h), ('mean of both', m),
                                                       ('choice by gauge', pick_t), ('choice by neighbours', pick_n),
                                                       ('best per gauge', np.maximum(e, h)))}
    best_single[p] = max(med['EMO-1'], med['HYPER-P'])
    keep = ((d[f'kgecal_{p}_hyperp'] > d[f'kgecal_{p}_emo']) == (h > e))[ok].mean()
    say(f'{p} (n {ok.sum()}): ' + ', '.join(f'{k} {v:.2f}' for k, v in med.items())
        + f'; gain of the choice by gauge over the better single product {med["choice by gauge"] - best_single[p]:+.2f}'
        + f'; winner of 2007-2014 still better in 2015-2022 at {pct(keep)}')

say('\n== Checks of Appendix F')
short = d.nobs < 5 * 365.25
say(f'gauges with fewer than five years of observations: {short.sum()}; no clear difference '
    f'{pct((d[short].cls == "no clear difference").mean())} against {pct((d[~short].cls == "no clear difference").mean())} for the others '
    f'and {pct((d.cls == "no clear difference").mean())} for all gauges')
root = d.loc[d.grdc_no == RHINE_OUTLET, 'root'].iloc[0]
r = d[d.root != root]
say(f'without the {(d.root == root).sum()} gauges of the Rhine river network: n {len(r)}, '
    f'HYPER-P better {pct((r.cls == "HYPER-P").mean())}, EMO-1 better {pct((r.cls == "EMO-1").mean())}')
for f, lab in (('emo', 'EMO-1'), ('hyperp', 'HYPER-P')):
    a, b = d[f'kgeval_p61_{f}'], d[f'kgeval_p68_{f}']
    ok = (a.notna() & b.notna() & d[f'kgecal_p61_{f}'].notna() & d[f'kgecal_p68_{f}'].notna()).values
    pick = np.where(d[f'kgecal_p61_{f}'] > d[f'kgecal_p68_{f}'], a, b)
    single = max(a[ok].median(), b[ok].median())
    say(f'choice of the parameter set by gauge with {lab}: {np.median(pick[ok]):.2f} against {single:.2f} for the better single set '
        f'({np.median(pick[ok]) - single:+.2f})')

(TABLE_DIR / 'europe_2x2_numbers.txt').write_text('\n'.join(lines) + '\n')
print(f'-> {TABLE_DIR / "europe_2x2_numbers.txt"}')
