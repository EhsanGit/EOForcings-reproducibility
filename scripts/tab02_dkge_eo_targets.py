"""Table 2 (tab:dkge): median change in daily KGE (2007-2022) of the 24 EO-target runs
against the reference with the same forcing (without Q: Default; with Q: Q-cal), one row
per objective and targets, H and E side by side; bold: significant gain
(median dKGE > 0 and p_BH < 0.05; Wilcoxon, Benjamini-Hochberg over 150 tests).

Inputs:  data/basins/delta_kge_significance_1km.csv
Outputs: output/tables/tab02_dkge_eo_targets.tex (LaTeX as in the manuscript),
         output/tables/tab02_dkge_eo_targets.csv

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


# --- Table 2: dKGE of the EO-target runs (Sect. 3.2) ---------------------------------
sig = pd.read_csv(C.data_file("basins", "delta_kge_significance_1km.csv"))
sig = sig[sig.family == "reference"].set_index(["experiment", "basin"])
lines = ["\\begin{tabular}{ll" + "rr" * 3 + "}", "\\tophline",
         " & & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{C.BASIN_LABEL[b]}}}" for b in C.BASINS) + " \\\\",
         "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
         "Objective & Targets & H & E & H$^{*}$ & E & H & E \\\\", "\\middlehline"]
for title, fams in GROUPS:
    ref = "Q-cal" if title.startswith("With ") else "Default"
    lines.append(f"\\multicolumn{{8}}{{l}}{{\\textit{{{title}; change against \\run{{{ref}}}}}}} \\\\")
    for obj, dec in fams:
        for k, (dh, de, tg) in enumerate(TARGETS):
            cells = [obj if k == 0 else "", tg]
            for b in C.BASINS:
                for d in (dh, de):
                    r = sig.loc[(f"exp{dec}{d}", b)]
                    v = fmt(r.median_dkge, 2)
                    # bold: significant gain over the reference
                    cells.append(f"\\textbf{{{v}}}" if r.p_bh < 0.05 and r.median_dkge > 0 else v)
            lines.append(" & ".join(cells) + " \\\\")
    lines.append("" if title.startswith("Without") else "\\bottomhline")
lines.append("\\end{tabular}")
lines.append("\\belowtable{$^{*}$\\,Rhine \\run{Q-cal}~(H) at 0.0625$^\\circ$ (Table~\\ref{tab:experiments}).}")
(OUT / "tab02_dkge_eo_targets.tex").write_text("\n".join(lines) + "\n")

rows = []
for title, fams in GROUPS:
    for obj, dec in fams:
        for dh, de, tg in TARGETS:
            for b in C.BASINS:
                for d, forc in ((dh, "H"), (de, "E")):
                    r = sig.loc[(f"exp{dec}{d}", b)]
                    rows.append(dict(experiment=f"exp{dec}{d}", run=C.run_label(f"exp{dec}{d}"), basin=b,
                                     forcing=forc, reference=C.run_label(r.reference), median_dkge=round(r.median_dkge, 4),
                                     p_bh=r.p_bh, bold=bool(r.p_bh < 0.05 and r.median_dkge > 0)))
pd.DataFrame(rows).to_csv(OUT / "tab02_dkge_eo_targets.csv", index=False)
print((OUT / "tab02_dkge_eo_targets.tex").read_text())
print(f"-> {OUT}/tab02_dkge_eo_targets.tex, .csv")
