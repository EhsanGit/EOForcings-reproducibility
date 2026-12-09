"""Shared constants, house style, experiment design and data helpers for the
figures of the EO forcings study (fig01_... to fig04_..., appendix figA1_... to figG3_...,
Supplement figS4/S5).
Kept in one place so that all figures describe the same experiments, references
and colours. House style: Helvetica at the printed size, figures drawn at the
Copernicus (Earth Observation) page width, bold panel letters, discrete colour
bars, 300 dpi PNG and PDF.

Experiments are named by what they calibrate, not by their ID (run_name):
  references:  Default (uncalibrated: exp10, exp30), Q-cal (calibrated on discharge alone:
               exp23 / exp27 at 1 km; Rhine Q-cal (H) is exp40 at 0.0625 deg), stored
               under the labels qcalH and qcalE
  EO targets:  <objective>-<targets>[+Q], e.g. SPAEF-SM, PD-SM+ET+Q
  forcing:     colour, and (H) or (E) after the run name (run_label): H = HYPER-P
               (x1-x4, exp30, qcalH), E = EMO-1 (Po, Rhine) / CHIRPS (Tugela);
               the product names are kept where the precipitation itself is shown

Colours, the same in every figure:
  forcing:   green = HYPER-P (x1-x4, exp30, qcalH), purple = EMO-1 in the
             Po and Rhine / CHIRPS in the Tugela (x5-x8, exp10, qcalE);
             open (hatched) boxes = uncalibrated references
  direction: blue = better, grey = within +-0.10, red = worse (maps, shares, heat maps)
  seasons:   DJF blue, MAM green, JJA orange, SON purple

Inputs:  data/basins/ (gauge-level tables, see data/README_data.md)
Outputs: none (helpers only); figures are written to output/figures/.

Author: Ehsan Modiri - UFZ
Date: 2026-10-21 (updated 2026-10-27; repository version 2026-12-09)
"""

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from eofo.paths import BASIN_DIR, FIG_DIR, data_file

REPO = BASIN_DIR.parents[1]
DATA_DIR = BASIN_DIR
PROC_DIR = BASIN_DIR
FIGURES_DIR = FIG_DIR

BASINS = ["po", "rhine", "tugela"]
BASIN_LABEL = {"po": "Po", "rhine": "Rhine", "tugela": "Tugela"}
WINDOW = "2007–2022"
TOLERANCE = 0.10     # +-KGE band for better / same / worse (WRR2)

# Page geometry: Copernicus two-column page width (17.4 cm). Figures are drawn at
# this width, so the font sizes below are the printed sizes.
WIDTH = 6.85
FONT = 7.0
FONT_SMALL = 6.2

INK = "#1a1a1a"
INK2 = "#4d4d4d"
MUTED = "#8c8c8c"
GRIDLINE = "#e6e6e6"
PRIMARY_INK, SECONDARY_INK = INK, INK2
# forcing colours from Paul Tol's bright scheme (as WRR2), kept apart from the blue-red
# better/worse scale
COLOR_EO = "#228833"
COLOR_CONV = "#AA3377"
COLOR_REF = "#6e6e6e"
COLOR_BETTER = "#2166ac"
COLOR_SAME = "#d9d9d9"
COLOR_WORSE = "#b2182b"
SEASON_COLOR = {"djf": "#0072B2", "mam": "#009E73", "jja": "#E69F00", "son": "#CC79A7"}
SEASON_LABEL = {"djf": "DJF", "mam": "MAM", "jja": "JJA", "son": "SON"}

FORCING_COLOR = {"EO": COLOR_EO, "EMO/CHIRPS": COLOR_CONV}
FORCING_LABEL = {"EO": "HYPER-P (H)", "EMO/CHIRPS": "EMO-1/CHIRPS (E)"}
FORCING_SHORT = {"EO": "H", "EMO/CHIRPS": "E"}   # forcing of a run: "Q-cal (H)"

# experiment -> (group, forcing, targets, objective); as DESIGN in src/analysis/kge_analysis.py
DESIGN = {
    "exp10": ("reference", "EMO/CHIRPS", "-", "-"),
    "qcalE": ("reference", "EMO/CHIRPS", "Q", "-"),
    "exp30": ("reference", "EO", "-", "-"),
    "qcalH": ("reference", "EO", "Q", "-"),
}
for _obj, _first in (("SPAEF", 3), ("PD", 5)):
    for _q, _dec in (("", _first), ("+Q", _first + 1)):
        for _forc, _off in (("EO", 0), ("EMO/CHIRPS", 4)):
            for _dig, _tgt in ((1, "SM"), (2, "ET"), (4, "SM+ET")):
                DESIGN[f"exp{_dec}{_dig + _off}"] = ("with Q" if _q else "without Q", _forc, _tgt + _q, _obj)

# Families in the order of the figures: (title, decade, objective, with Q)
FAMILIES = [
    ("SPAEF", 3, "SPAEF", False),
    ("SPAEF + Q", 4, "SPAEF", True),
    ("PD", 5, "PD", False),
    ("PD + Q", 6, "PD", True),
]
TARGET_DIGITS = {"EO": (1, 2, 4), "EMO/CHIRPS": (5, 6, 8)}
TARGET_SHORT = {1: "SM", 2: "ET", 4: "SM+ET", 5: "SM", 6: "ET", 8: "SM+ET"}
REFERENCES = ["exp30", "exp10", "qcalH", "qcalE"]
REF_TEXT = {"exp10": "Default (E)", "exp30": "Default (H)", "qcalE": "Q-cal (E)", "qcalH": "Q-cal (H)"}
# Q-cal (H) in the Rhine is still exp40 (0.0625 deg, 2012-2022): asterisk in figures
QCAL_FALLBACK = {("qcalH", "rhine")}


def forcing_name(forcing, basin=None):
    """HYPER-P, or the conventional product of the basin (EMO-1 in Europe, CHIRPS in the Tugela)."""
    if forcing == "EO":
        return "HYPER-P"
    return {"po": "EMO-1", "rhine": "EMO-1", "tugela": "CHIRPS"}.get(basin, "EMO-1/CHIRPS")


def run_name(exp):
    """Name of an experiment by what it calibrates: Default, Q-cal, SPAEF-SM, PD-SM+ET+Q, ..."""
    group, _, targets, objective = DESIGN[exp]
    if group == "reference":
        return "Q-cal" if targets == "Q" else "Default"
    return f"{objective}-{targets}"


def run_label(exp, basin=None):
    """run_name() with the forcing, for figures that show both forcings: 'PD-SM+Q (H)'."""
    return f"{run_name(exp)} ({FORCING_SHORT[DESIGN[exp][1]]})"


def reference_of(exp):
    group, forcing, _, _ = DESIGN[exp]
    if group == "reference":
        return None
    if group == "with Q":
        return "qcalH" if forcing == "EO" else "qcalE"
    return "exp30" if forcing == "EO" else "exp10"


def calibrated():
    """EO-target experiments in figure order: family, then EO (x1, x2, x4), then EMO/CHIRPS."""
    return [f"exp{dec}{d}" for _, dec, _, _ in FAMILIES for f in ("EO", "EMO/CHIRPS") for d in TARGET_DIGITS[f]]


def apply_house_style():
    """Matplotlib rcParams shared by every figure (as in the snow-depth study)."""
    import matplotlib as mpl
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Helvetica", "mathtext.it": "Helvetica:italic",
        "mathtext.bf": "Helvetica:bold", "mathtext.sf": "Helvetica",
        "font.size": FONT, "axes.titlesize": FONT, "axes.labelsize": FONT,
        "xtick.labelsize": FONT_SMALL, "ytick.labelsize": FONT_SMALL, "legend.fontsize": FONT_SMALL,
        "axes.titleweight": "normal", "axes.titlelocation": "left", "axes.titlepad": 4,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "axes.edgecolor": INK2, "axes.linewidth": 0.5, "axes.labelcolor": INK, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "grid.color": GRIDLINE, "grid.linewidth": 0.4, "axes.axisbelow": True,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "lines.linewidth": 1.1, "lines.markersize": 3.2, "patch.linewidth": 0.5,
        "legend.frameon": False, "legend.handlelength": 1.8, "legend.borderaxespad": 0.3,
        "legend.columnspacing": 1.2, "legend.handletextpad": 0.5,
        "hatch.linewidth": 0.5,
        "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def panel_title(ax, letter, text="", **kw):
    """Left-aligned panel title with a bold letter: '(a) text'."""
    t = rf"$\mathbf{{({letter})}}$" + (f"  {text}" if text else "")
    ax.set_title(t, loc="left", **kw)


def hgrid(ax):
    ax.grid(True, axis="y", color=GRIDLINE, lw=0.4)


def discrete_cmap(name, n, lo=0.0, hi=1.0):
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    return ListedColormap(plt.get_cmap(name)(np.linspace(lo, hi, n)))


def style_colorbar(cb, label=None):
    cb.outline.set_linewidth(0.4)
    cb.outline.set_edgecolor(INK2)
    cb.ax.tick_params(width=0.4, length=2, labelsize=FONT_SMALL)
    if label:
        cb.set_label(label, fontsize=FONT)


def save_figure(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES_DIR / f"{name}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.02)
    print(f"Saved: {FIGURES_DIR / name}.png")


def boxplot(ax, v, x, color, filled=True, width=0.62, lw=0.8):
    """One box (quartiles, whiskers at the 5th-95th percentiles), filled or hatched (uncalibrated)."""
    bp = ax.boxplot(v, positions=[x], widths=width, patch_artist=True, whis=(5, 95), showfliers=False,
                    medianprops=dict(color=INK, lw=1.0), whiskerprops=dict(color=color, lw=lw),
                    capprops=dict(color=color, lw=lw), boxprops=dict(edgecolor=color, lw=lw))
    box = bp["boxes"][0]
    if filled:
        box.set_facecolor(color)
        box.set_alpha(0.5)
    else:
        box.set_facecolor("white")
        box.set_hatch("//////")
    return bp


# ------------------------------------------------------------------ data
def load_gauges():
    """Per-gauge daily KGE and components over the common window, all experiments."""
    g = pd.read_csv(data_file("basins", "kge_gauges_window_1km.csv"))
    return g[g.experiment.isin(DESIGN)]


def load_proc(name):
    return pd.read_csv(data_file("basins", name))


def load_convergence():
    """DDS traces and cost records of the calibrations with a complete iteration record
    (iterations 0-499 of one run). exp58 Tugela stops at 420 iterations and its trace
    holds several overlapping records, so it is left out."""
    t, c = load_proc("dds_traces.csv"), load_proc("calibration_cost.csv")
    t, c = t[t.experiment.isin(DESIGN)], c[c.experiment.isin(DESIGN)]   # Q-cal as qcalH / qcalE
    ok = {k for k, d in t.groupby(["experiment", "basin"])
          if len(d) == 500 and (np.diff(d.iteration.to_numpy()) == 1).all()}
    ok &= set(zip(c[c.n_iter == 499].experiment, c[c.n_iter == 499].basin))
    keep = lambda df: df[[k in ok for k in zip(df.experiment, df.basin)]]
    return keep(t), keep(c)


def common_stations(g, exps, basin):
    sets = [set(g[(g.experiment == e) & (g.basin == basin)].station) for e in exps]
    return sorted(set.intersection(*sets))


def paired(g, a, b, basin, col="kge"):
    """a - b per gauge on the stations both evaluate; DataFrame with x (a), y (b), d."""
    x = g[(g.experiment == a) & (g.basin == basin)].set_index("station")[col]
    y = g[(g.experiment == b) & (g.basin == basin)].set_index("station")[col]
    s = x.index.intersection(y.index)
    d = pd.DataFrame({"x": x.loc[s], "y": y.loc[s]})
    d["d"] = d.x - d.y
    return d.dropna()


def stats(d):
    v = np.asarray(d, float)
    v = v[np.isfinite(v)]
    p = np.nan
    if len(v) >= 10 and np.any(v != 0):
        p = wilcoxon(v).pvalue
    return dict(n=len(v), median=np.median(v) if len(v) else np.nan,
                win=(v > 0).mean() if len(v) else np.nan, p=p,
                better=(v > TOLERANCE).mean(), worse=(v < -TOLERANCE).mean())


def p_text(p, name="p"):
    if not np.isfinite(p):
        return f"{name} = n/a"
    return f"{name} < 0.001" if p < 0.001 else f"{name} = {p:.3f}" if p < 0.01 else f"{name} = {p:.2f}"


_SIG = None


def significance(a, b, basin):
    global _SIG
    if _SIG is None:
        _SIG = pd.read_csv(data_file("basins", "delta_kge_significance_1km.csv")).set_index(["experiment", "reference", "basin"])
    r = _SIG.loc[(a, b, basin)]
    if isinstance(r, pd.DataFrame):
        r = r.iloc[0]
    return r


def stats_bh(g, a, b, basin):
    """stats() of the paired dKGE a - b plus the BH-adjusted p and bootstrap intervals."""
    s = stats(paired(g, a, b, basin).d)
    r = significance(a, b, basin)
    assert r.n_gauges == s["n"] and abs(r.median_dkge - s["median"]) < 1e-9, (a, b, basin)
    s.update(p_bh=r.p_bh, med_lo=r.median_dkge_lo, med_hi=r.median_dkge_hi,
             win_lo=r.win_rate_lo, win_hi=r.win_rate_hi)
    return s


def ecdf(v):
    v = np.sort(np.asarray(v, float))
    v = v[np.isfinite(v)]
    return v, np.arange(1, len(v) + 1) / len(v)


def clip_low(v, lo):
    v = np.asarray(v, float)
    return np.maximum(v, lo), int((v < lo).sum())


def star(v):
    """Closeness-to-one score of a ratio, exp(-|ln v|) (alpha*, beta* of WRR2)."""
    v = np.asarray(v, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(v > 0, np.exp(-np.abs(np.log(v))), np.nan)


# --- grouped labels ---------------------------------------------------------------------
# The runs fall into five groups: the references and the four families of EO-target
# calibrations (objective SPAEF or PD, without or with Q). Figures label each run by its
# targets only and name the groups once, above the columns (x axis) or as brackets left of
# the rows (heat maps), instead of repeating "SPAEF-" or "PD-" on every label.
FAMILY_TITLE = {3: "SPAEF", 4: "SPAEF + Q", 5: "PD", 6: "PD + Q"}


def short_label(exp):
    """Label of a run inside its group: 'Default', 'Q-cal' or the targets ('SM', 'ET', 'SM+ET')."""
    group, _, targets, _ = DESIGN[exp]
    return run_name(exp) if group == "reference" else targets.replace("+Q", "")


def group_of(exp):
    return "Reference" if DESIGN[exp][0] == "reference" else FAMILY_TITLE[int(exp[3])]


def column_groups(ax, exps, y=1.02, separators=True, titles=True, fontsize=None):
    """Group titles above runs placed at x = 0, 1, ...; vertical lines between the groups."""
    i = 0
    tr = ax.get_xaxis_transform()
    while i < len(exps):
        j = i
        while j + 1 < len(exps) and group_of(exps[j + 1]) == group_of(exps[i]):
            j += 1
        if titles:
            ax.text((i + j) / 2, y, group_of(exps[i]), transform=tr, ha="center", va="bottom",
                    fontsize=fontsize or FONT, fontweight="bold", color=INK)
        if separators and j + 1 < len(exps):
            ax.axvline(j + 0.5, color=MUTED, lw=0.5)
        i = j + 1


def _runs_of(exps, key):
    """Consecutive index ranges (i, j, value) with the same key."""
    out, i = [], 0
    while i < len(exps):
        j = i
        while j + 1 < len(exps) and key(exps[j + 1]) == key(exps[i]):
            j += 1
        out.append((i, j, key(exps[i])))
        i = j + 1
    return out


def row_groups(ax, exps, offset=30, colour_by_forcing=True):
    """Heat-map rows (y = 0, 1, ... top down) labelled by targets, with two bracket levels at
    the left: without or with Q inside, objective (SPAEF, PD) outside; references apart."""
    from matplotlib.transforms import offset_copy
    ax.set_yticks(range(len(exps)))
    ax.set_yticklabels([short_label(e) for e in exps])
    for k, e in enumerate(exps):
        ax.get_yticklabels()[k].set_color(FORCING_COLOR[DESIGN[e][1]] if colour_by_forcing else INK)
    tr = ax.get_yaxis_transform()

    def bracket(i, j, text, off):
        ax.plot([0, 0], [i - 0.4, j + 0.4], transform=offset_copy(tr, fig=ax.figure, x=-off, units="points"),
                color=INK2, lw=0.6, clip_on=False)
        ax.text(0, (i + j) / 2, text, transform=offset_copy(tr, fig=ax.figure, x=-off - 2, units="points"),
                rotation=90, ha="right", va="center", fontsize=FONT_SMALL, color=INK)

    inner = lambda e: "ref" if DESIGN[e][0] == "reference" else ("without Q" if int(e[3]) in (3, 5) else "with Q")
    outer = lambda e: "Reference" if DESIGN[e][0] == "reference" else DESIGN[e][3]
    for i, j, g in _runs_of(exps, inner):
        if g != "ref":
            bracket(i, j, g, offset)
    for i, j, g in _runs_of(exps, outer):
        bracket(i, j, g, offset if g == "Reference" else offset + 11)
