"""Table 3 (tab:regime): median flow-regime signatures FHV, BLV and RB (%) of daily
discharge (2007-2022) for the references and the runs without discharge in the objective,
per forcing, over the gauges evaluated by every run; bold: closer to zero than Default
with the same forcing by more than 10 percentage points.

Inputs:  data/basins/flow_regime_gauges_1km.csv, low_flow_gauges_1km.csv
Outputs: output/tables/tab03_flow_regime.tex (LaTeX as in the manuscript),
         output/tables/tab03_flow_regime.csv

Author: Ehsan Modiri - UFZ
Date: 2026-10-27 (updated 2026-12-09)
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd

from eofo import common as C
from eofo.paths import TABLE_DIR

OUT = TABLE_DIR


def num(v, fmt="{:+.2f}"):
    return fmt.format(v).replace("-", "$-$").replace("+0.00", "0.00").replace("$-$0.00", "0.00")


def rows_by_family():
    """EO-target runs in the order of Table 1: without Q (SPAEF, PD), then with Q; H before E."""
    out = []
    for with_q in (False, True):
        for _, dec, obj, q in C.FAMILIES:
            if q != with_q:
                continue
            for forcing, digits in (("EO", (1, 2, 4)), ("EMO/CHIRPS", (5, 6, 8))):
                out += [f"exp{dec}{d}" for d in digits]
        out.append(None)
    return out[:-1]


# layout shared by both tables: one row per objective and target set, grouped by family,
# with the two forcings next to each other
GROUPS = [("Without discharge in the objective", [("SPAEF", 3), ("PD", 5)]),
          ("With discharge in the objective", [("SPAEF", 4), ("PD", 6)])]
TARGETS = [(1, 5, "SM"), (2, 6, "ET"), (4, 8, "SM+ET")]


def fmt(v, digits):
    if round(v, digits) == 0:
        return "0" if digits == 0 else "0." + "0" * digits
    return f"{v:+.{digits}f}".replace("-", "$-$")


# --- Table 3: flow-regime signatures (Sect. 3.4) ----------------------------------------
f = C.load_proc("flow_regime_gauges_1km.csv").merge(C.load_proc("low_flow_gauges_1km.csv"),
                                                    on=["experiment", "basin", "station"], how="left")
f["rb"] = 100 * (f.rb_sim / f.rb_obs - 1)
SIG = [("fhv", "FHV"), ("blv", "BLV"), ("rb", "RB")]
allexp = C.REFERENCES + C.calibrated()
med, n = {}, {}
for b in C.BASINS:
    st = C.common_stations(f, allexp, b)
    n[b] = len(st)
    med[b] = f[(f.basin == b) & f.station.isin(st)].groupby("experiment")[[s for s, _ in SIG]].median()


def cell(v, ref=None):
    """Signature in %, no plus sign; bold if the run is closer to the observed value (zero)
    than the uncalibrated reference (Default, same forcing) by more than 10 percentage points."""
    t = "0" if round(v) == 0 else f"{v:.0f}".replace("-", "$-$")
    return f"\\textbf{{{t}}}" if ref is not None and abs(v) < abs(ref) - 10 else t


# two blocks (HYPER-P, EMO-1/CHIRPS); references and the runs without Q, whose hydrograph
# changes most; the runs with Q stay close to Q-cal (Fig. E1)
ROWS = [("Reference", "Default", "--", ("exp30", "exp10")), ("", "Q-cal", "Q", ("qcalH", "qcalE"))]
for obj, dec in (("SPAEF", 3), ("PD", 5)):
    for k, (dh, de, tg) in enumerate(TARGETS):
        ROWS.append(("without Q" if k == 0 and obj == "SPAEF" else "", obj if k == 0 else "", tg,
                     (f"exp{dec}{dh}", f"exp{dec}{de}")))
ncol = 2 + 3 * len(SIG)
lines = ["\\begin{tabular}{ll" + "r" * (3 * len(SIG)) + "}", "\\tophline",
         " & & " + " & ".join(f"\\multicolumn{{{len(SIG)}}}{{c}}{{{C.BASIN_LABEL[b]}}}" for b in C.BASINS) + " \\\\",
         "".join(f"\\cmidrule(lr){{{3 + len(SIG) * j}-{2 + len(SIG) * (j + 1)}}}" for j in range(3)),
         "Run & Targets" + "".join(f" & {t}" for _, t in SIG) * 3 + " \\\\"]
for k, title in enumerate(("HYPER-P (H)", "EMO-1/CHIRPS (E)")):
    lines += ["\\middlehline" if k == 0 else "", f"\\multicolumn{{{ncol}}}{{l}}{{\\textit{{{title}}}}} \\\\"]
    for _, obj, tg, exps in ROWS:
        name = obj if obj in ("Default", "Q-cal") else obj
        tgt = "" if obj in ("Default", "Q-cal") else tg
        e = exps[k]
        d0 = ROWS[0][3][k]
        star = lambda b: "$^{*}$" if (e, b) in C.QCAL_FALLBACK else ""
        lines.append(" & ".join([name, tgt] + [cell(med[b].loc[e, s_], None if e in ("exp10", "exp30") else med[b].loc[d0, s_]) + star(b)
                                               for b in C.BASINS for s_, _ in SIG]) + " \\\\")
lines += ["\\bottomhline", "\\end{tabular}",
          "\\belowtable{$^{*}$\\,Rhine \\run{Q-cal}~(H) at 0.0625$^\\circ$ (Table~\\ref{tab:experiments}).}"]
(OUT / "tab03_flow_regime.tex").write_text("\n".join(lines) + "\n")
rows = []
for b in C.BASINS:
    for e in C.REFERENCES + [x for x in C.calibrated() if x[3] in "35"]:
        rows.append(dict(experiment=e, run=C.run_label(e), basin=b,
                         **{t: round(med[b].loc[e, s_], 2) for s_, t in SIG}))
pd.DataFrame(rows).to_csv(OUT / "tab03_flow_regime.csv", index=False)
print((OUT / "tab03_flow_regime.tex").read_text())
print(f"-> {OUT}/tab03_flow_regime.tex, .csv")
