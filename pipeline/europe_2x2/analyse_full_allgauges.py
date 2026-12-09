#!/usr/bin/env python3
"""
analyse_full_allgauges.py: as analyse_full.py, but every gauge with >= 730 observed days
in 2007-2022 (the basin-study rule, 2026-12-04) instead of >= 60 % observed days. Europe 2x2 full runs (2007-2022), where EMO-1 or HYPER-P gives better discharge,
how much, and why; and what an ensemble of the two forcings gains.
Part A (performance): KGE and parts (r, beta, alpha), PBIAS, high/low-flow bias per gauge and run;
  dKGE = KGE(HYPER-P) - KGE(EMO-1) per parameter set with a year-block bootstrap (500): a forcing wins
  at a gauge only if the 90 % interval of dKGE excludes 0 under BOTH parameter sets.
  Nested gauges: SCC gauge tree from the network restart; shares also by own-zone area and for
  headwater gauges (no gauge upstream).
  Ensembles: mean of the two forcings; per-gauge choice from 2007-2014 tested on 2015-2022;
  choice from the 10 nearest gauges outside the gauge's own river tree (transfer to ungauged areas).
Part B (drivers, if analysis_full/drivers/*.npz exist): catchment precipitation of both products,
  snowfall fraction, aridity, elevation; water-balance check (Qobs / P); decision tree.
Author: Ehsan Modiri - UFZ, 2026-11-22
"""
import os
import numpy as np
import pandas as pd
import netCDF4 as nc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cf

R = "/data/4dhydro/mhm_output/europe_2x2/v2_fao_euhicam"
# outputs in the study save tree (per-study rule); drivers from the nohup job next to the runs
A = "/data/4dhydro/data/processed/eo_forcings/saves_eo_forcings/europe_2x2/analysis_full_allgauges_20261204_v2"
DRV = f"{R}/analysis_full/drivers"
S = "/data/4dhydro/data/processed/europe_2x2/setup_common_fao_euhicam_v2"
NET = f"{R}/network_ds3/restart/mRM_restart_network.nc"
RUNS = ["p61_emo", "p61_hyperp", "p68_emo", "p68_hyperp"]
Y0, Y1, YSPLIT = 2007, 2022, 2014        # forward-run period of the manuscript; split 2007-2014 / 2015-2022
MINDAYS, NBOOT = 730, 500
rng = np.random.default_rng(1)
if os.path.exists(A):
    raise SystemExit(f"{A} exists")
os.makedirs(f"{A}/fig")
rep = open(f"{A}/REPORT_full.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); rep.write(s + "\n"); rep.flush()


# ---------- data
ids = [int(l.split("=")[1]) for l in open(f"{S}/gauges_master/evaluation_gauges.nml") if l.strip().startswith("gauge_id")]
Q, OBS, YR = {}, None, None
for r in RUNS:
    d = pd.read_csv(f"{R}/{r}/output_full/daily_discharge.out", sep=r"\s+")
    d = d[(d["Year"] >= Y0) & (d["Year"] <= Y1)]
    Q[r] = d[[f"Qsim_{g:010d}" for g in ids]].values
    if OBS is None:
        OBS = d[[f"Qobs_{g:010d}" for g in ids]].values
        OBS = np.where(OBS >= 0, OBS, np.nan)
        YR = d["Year"].values
for p in ("p61", "p68"):
    Q[f"{p}_ens"] = (Q[f"{p}_emo"] + Q[f"{p}_hyperp"]) / 2
ALL = list(Q)
gi = pd.read_csv(f"{S}/gauges_master/gauges.csv").set_index("grdc_no").loc[ids]

# ---------- SCC gauge tree
d = nc.Dataset(NET)
gnode = np.array(d["gaugeNodeList"][:], dtype=np.int64)
fr, to = np.array(d["LN_fromN"][:], dtype=np.int64), np.array(d["LN_toN"][:], dtype=np.int64)
down = np.zeros(int(d["nodeArea"].shape[0]) + 1, dtype=np.int64)
down[fr] = to
node2g = {n: k for k, n in enumerate(gnode)}
parent = np.full(len(ids), -1)
for k, n in enumerate(gnode):
    x = down[n]
    while x > 0:
        if x in node2g:
            parent[k] = node2g[x]; break
        x = down[x]
children = [[] for _ in ids]
for k, p in enumerate(parent):
    if p >= 0:
        children[p].append(k)
root = np.arange(len(ids))
for k in range(len(ids)):
    x = k
    while parent[x] >= 0:
        x = parent[x]
    root[k] = x
headwater = np.array([len(c) == 0 for c in children])
say(f"gauges {len(ids)}; nested in another gauge {int((parent >= 0).sum())}; headwater (no gauge upstream) {int(headwater.sum())}; river trees {len(set(root))}")


def kge_parts(s, o):
    r = np.corrcoef(s, o)[0, 1]
    b, a = s.mean() / o.mean(), s.std() / o.std()
    return 1 - np.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2), r, b, a


def kge_vec(S_, O_):
    """KGE for columns of masked arrays (same mask)."""
    m = np.isfinite(O_)
    n = m.sum(0)
    So, Oo = np.where(m, S_, 0), np.where(m, O_, 0)
    ms, mo = So.sum(0) / n, Oo.sum(0) / n
    vs = (np.where(m, S_ - ms, 0) ** 2).sum(0) / n
    vo = (np.where(m, O_ - mo, 0) ** 2).sum(0) / n
    cov = (np.where(m, (S_ - ms) * (O_ - mo), 0)).sum(0) / n
    r = cov / np.sqrt(vs * vo)
    return 1 - np.sqrt((r - 1) ** 2 + (np.sqrt(vs / vo) - 1) ** 2 + (ms / mo - 1) ** 2)


# ---------- part A: metrics
years = np.arange(Y0, Y1 + 1)
rows = []
for k, g in enumerate(ids):
    o = OBS[:, k]
    m = np.isfinite(o)
    if m.sum() < MINDAYS or np.nanmean(o) <= 0 or np.nanstd(o) <= 0:
        continue
    row = {"k": k, "grdc_no": g, "lat": gi.at[g, "lat"], "lon": gi.at[g, "lon"], "area": gi.at[g, "own_area"],
           "headwater": headwater[k], "nested": parent[k] >= 0, "root": root[k], "nobs": int(m.sum())}
    oq95, oq10 = np.percentile(o[m], 95), np.percentile(o[m], 10)
    for r in ALL:
        s = Q[r][m, k]
        kg, rr, b, a = kge_parts(s, o[m])
        row.update({f"kge_{r}": kg, f"r_{r}": rr, f"beta_{r}": b, f"alpha_{r}": a,
                    f"pbias_{r}": 100 * (b - 1),
                    f"q95_{r}": np.percentile(s, 95) / oq95, f"q10_{r}": np.percentile(s, 10) / max(oq10, 1e-6)})
        for half, sel in (("cal", YR <= YSPLIT), ("val", YR > YSPLIT)):
            mm = m & sel
            row[f"kge{half}_{r}"] = kge_parts(Q[r][mm, k], o[mm])[0] if mm.sum() > 365 and np.std(o[mm]) > 0 else np.nan
    rows.append(row)
df = pd.DataFrame(rows).set_index("grdc_no")
say(f"evaluated gauges (>= {MINDAYS} obs days {Y0}-{Y1}): {len(df)} (headwater {int(df.headwater.sum())})")

say("\n== Skill per run (median over gauges)")
for r in ALL:
    k = df[f"kge_{r}"]
    say(f"{r:11s} KGE {k.median():.3f} (25-75% {k.quantile(.25):.2f} to {k.quantile(.75):.2f}), KGE>0 {(k > 0).mean():.0%}, "
        f"r {df[f'r_{r}'].median():.2f}, beta {df[f'beta_{r}'].median():.2f}, alpha {df[f'alpha_{r}'].median():.2f}, "
        f"PBIAS {df[f'pbias_{r}'].median():+.1f}%, |PBIAS|<25% {(abs(df[f'pbias_{r}']) < 25).mean():.0%}, "
        f"Q95 ratio {df[f'q95_{r}'].median():.2f}, Q10 ratio {df[f'q10_{r}'].median():.2f}")

# ---------- bootstrap of dKGE over years
yidx = [np.nonzero(YR == y)[0] for y in years]
K = df["k"].values
ci = {}
for p in ("p61", "p68"):
    H, E, O_ = Q[f"{p}_hyperp"][:, K], Q[f"{p}_emo"][:, K], OBS[:, K]
    bs = np.empty((NBOOT, len(K)))
    for b in range(NBOOT):
        sel = np.concatenate([yidx[i] for i in rng.integers(0, len(years), len(years))])
        bs[b] = kge_vec(H[sel], O_[sel]) - kge_vec(E[sel], O_[sel])
    ci[p] = (np.nanpercentile(bs, 5, 0), np.nanpercentile(bs, 95, 0))
    df[f"dkge_{p}"] = df[f"kge_{p}_hyperp"] - df[f"kge_{p}_emo"]
    df[f"dlo_{p}"], df[f"dhi_{p}"] = ci[p]
hw = (df.dlo_p61 > 0) & (df.dlo_p68 > 0)
ew = (df.dhi_p61 < 0) & (df.dhi_p68 < 0)
tie = (df.dlo_p61 <= 0) & (df.dhi_p61 >= 0) & (df.dlo_p68 <= 0) & (df.dhi_p68 >= 0)
conflict = ((df.dlo_p61 > 0) & (df.dhi_p68 < 0)) | ((df.dhi_p61 < 0) & (df.dlo_p68 > 0))
df["cls"] = np.select([hw, ew, conflict, tie], ["HYPER-P", "EMO-1", "opposite by parameters", "no clear difference"],
                      "one parameter set only")

# own-zone area (L0 zone of each gauge): area-weighted shares count every km2 once
own = np.array([gi.at[g, "own_area"] for g in ids], dtype=float)
zone = own.copy()
for k in range(len(ids)):
    for c in children[k]:
        zone[k] -= own[c]
df["zone_area"] = np.clip(zone[df["k"].values], 0, None)

say("\n== Which forcing is better (90% bootstrap interval of dKGE over years, both parameter sets)")
tab = pd.DataFrame({"all gauges": df["cls"].value_counts(normalize=True),
                    "headwater only": df[df.headwater]["cls"].value_counts(normalize=True),
                    "by own-zone area": df.groupby("cls")["zone_area"].sum() / df["zone_area"].sum()})
tab["n gauges"] = df["cls"].value_counts()
say(tab.to_string(float_format=lambda v: f"{v:.0%}" if v <= 1 else f"{v:.0f}"))
say("home advantage: p61 was calibrated with HYPER-P (exp61, PD-SM+Q (H)), p68 with EMO-1 (exp68, PD-SM+ET+Q (E)); "
    f"median dKGE (H - E) under p61 {df.dkge_p61.median():+.3f}, under p68 {df.dkge_p68.median():+.3f}")
say(f"sign agreement of dKGE p61 vs p68: {(np.sign(df.dkge_p61) == np.sign(df.dkge_p68)).mean():.0%}, "
    f"correlation {np.corrcoef(df.dkge_p61, df.dkge_p68)[0, 1]:.2f}")

say("\n== How much (median dKGE among winners; positive = winner's advantage)")
for c in ("HYPER-P", "EMO-1"):
    s = df[df.cls == c]
    dm = (s.dkge_p61 + s.dkge_p68) / 2
    say(f"{c}: n {len(s)}, advantage median {abs(dm).median():.2f}, 25-75% {abs(dm).quantile(.25):.2f}-{abs(dm).quantile(.75):.2f}")

say("\n== Why: medians of KGE parts and flow ratios per class (both parameter sets pooled; E = EMO-1, H = HYPER-P)")
t = []
for c, s in df.groupby("cls"):
    row = {"class": c, "n": len(s)}
    for q in ("beta", "alpha", "r", "q95", "q10"):
        row[f"{q}_E"] = np.median(np.r_[s[f"{q}_p61_emo"], s[f"{q}_p68_emo"]])
        row[f"{q}_H"] = np.median(np.r_[s[f"{q}_p61_hyperp"], s[f"{q}_p68_hyperp"]])
    row["lat"] = s.lat.median(); row["area"] = s.area.median()
    t.append(row)
say(pd.DataFrame(t).set_index("class").to_string(float_format=lambda v: f"{v:.2f}"))

say("\n== Which KGE part decides (winner's gain in each part, gauges with a robust winner)")
for p in ("p61", "p68"):
    s = df[df.cls.isin(["HYPER-P", "EMO-1"])]
    sg = np.where(s.cls == "HYPER-P", 1, -1)
    gain = pd.DataFrame({
        "timing (r)": sg * (s[f"r_{p}_hyperp"] - s[f"r_{p}_emo"]),
        "volume (beta)": sg * (abs(s[f"beta_{p}_emo"] - 1) - abs(s[f"beta_{p}_hyperp"] - 1)),
        "variability (alpha)": sg * (abs(s[f"alpha_{p}_emo"] - 1) - abs(s[f"alpha_{p}_hyperp"] - 1))})
    say(f"{p}: largest gain in " + ", ".join(f"{k} {v:.0%}" for k, v in gain.idxmax(axis=1).value_counts(normalize=True).items()))

# regions: countries from GRDC numbers (first 4 digits: WMO region + country code)
say("\n== By region (latitude band) and catchment size")
df["band"] = pd.cut(df.lat, [30, 42, 46, 50, 55, 60, 65, 75], labels=["<42", "42-46", "46-50", "50-55", "55-60", "60-65", ">65"])
df["size"] = pd.cut(df.area, [0, 300, 1000, 5000, 50000, 2e6], labels=["<300", "300-1k", "1k-5k", "5k-50k", ">50k"])
for col in ("band", "size"):
    say(df.groupby(col, observed=True).agg(n=("cls", "size"), dKGE_p61=("dkge_p61", "median"), dKGE_p68=("dkge_p68", "median"),
        H=("cls", lambda s: (s == "HYPER-P").mean()), E=("cls", lambda s: (s == "EMO-1").mean()),
        none=("cls", lambda s: (s == "no clear difference").mean())).to_string(float_format=lambda v: f"{v:.2f}"))

# ---------- ensembles
say("\n== Ensembles of the two forcings (KGE in 2015-2022 for the choice rules; medians)")
lat, lon = np.deg2rad(df.lat.values), np.deg2rad(df.lon.values)
xyz = np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
dist = 1 - xyz @ xyz.T
rootv = df.root.values
for p in ("p61", "p68"):
    e, h, m = df[f"kgeval_{p}_emo"], df[f"kgeval_{p}_hyperp"], df[f"kgeval_{p}_ens"]
    ok = e.notna() & h.notna() & df[f"kgecal_{p}_emo"].notna()
    pick_t = np.where(df[f"kgecal_{p}_hyperp"] > df[f"kgecal_{p}_emo"], h, e)
    # neighbours: 10 nearest gauges outside the own river tree, majority of their full-period winner
    better_h = (df[f"dkge_{p}"] > 0).values
    pick_n = np.empty(len(df))
    for i in range(len(df)):
        dd = dist[i].copy(); dd[rootv == rootv[i]] = np.inf
        nb = np.argsort(dd)[:10]
        pick_n[i] = h.iloc[i] if better_h[nb].mean() > 0.5 else e.iloc[i]
    best = np.maximum(e, h)
    res = {"EMO-1": e, "HYPER-P": h, "mean of both": m, "choice from 2007-2014": pd.Series(pick_t, index=df.index),
           "choice from neighbours": pd.Series(pick_n, index=df.index), "best per gauge (upper limit)": best}
    say(f"{p}: " + ", ".join(f"{k} {v[ok].median():.3f}" for k, v in res.items()))
    say(f"{p}: mean of both >= better product - 0.05 at {(m[ok] >= best[ok] - 0.05).mean():.0%}, "
        f"below worse product at {(m[ok] < np.minimum(e, h)[ok]).mean():.0%}; full period: mean {df[f'kge_{p}_ens'].median():.3f}, "
        f"E {df[f'kge_{p}_emo'].median():.3f}, H {df[f'kge_{p}_hyperp'].median():.3f}")
    say(f"{p}: winner in 2007-2014 still better in 2015-2022 at {((df[f'kgecal_{p}_hyperp'] > df[f'kgecal_{p}_emo']) == (h > e))[ok].mean():.0%} of gauges")

df.to_csv(f"{A}/gauge_metrics_full.csv")


# ---------- figures part A
def base(ax, title):
    ax.set_extent([-11, 42, 35, 71.5], crs=ccrs.PlateCarree())
    ax.add_feature(cf.LAND, color="#f2f2f2"); ax.add_feature(cf.COASTLINE, lw=0.4); ax.add_feature(cf.BORDERS, lw=0.2)
    ax.set_title(title, fontsize=10)


proj = ccrs.LambertAzimuthalEqualArea(10, 52)
col = {"HYPER-P": "#2166ac", "EMO-1": "#b2182b", "no clear difference": "#bdbdbd",
       "one parameter set only": "#fdb863", "opposite by parameters": "#7b3294"}
fig = plt.figure(figsize=(15, 7.5))
ax = fig.add_subplot(1, 2, 1, projection=proj); base(ax, "Better forcing (90% interval excludes 0 under both parameter sets)")
for c in ["no clear difference", "one parameter set only", "opposite by parameters", "EMO-1", "HYPER-P"]:
    s = df[df.cls == c]
    ax.scatter(s.lon, s.lat, s=7, c=col[c], label=f"{c} ({len(s)})", transform=ccrs.PlateCarree(), lw=0)
ax.legend(loc="upper left", fontsize=7.5, markerscale=2, framealpha=0.9)
ax = fig.add_subplot(1, 2, 2, projection=proj); base(ax, "How much: KGE(HYPER-P) - KGE(EMO-1), mean of p61 and p68")
dm = ((df.dkge_p61 + df.dkge_p68) / 2).values
o = np.argsort(abs(dm))
sc = ax.scatter(df.lon.values[o], df.lat.values[o], c=dm[o], s=7, cmap="RdBu", vmin=-0.4, vmax=0.4, transform=ccrs.PlateCarree(), lw=0)
plt.colorbar(sc, ax=ax, shrink=0.75, extend="both", label="dKGE (blue: HYPER-P better, red: EMO-1 better)")
fig.suptitle(f"Europe 2x2 full runs, {Y0}-{Y1}, {len(df)} GRDC gauges", fontsize=11)
fig.savefig(f"{A}/fig/map_winner.png", dpi=150, bbox_inches="tight"); plt.close(fig)

fig = plt.figure(figsize=(15, 7.5))
ax = fig.add_subplot(1, 2, 1, projection=proj); base(ax, "Volume: |beta-1| EMO-1 minus |beta-1| HYPER-P (mean p61, p68)")
v = ((abs(df.beta_p61_emo - 1) - abs(df.beta_p61_hyperp - 1) + abs(df.beta_p68_emo - 1) - abs(df.beta_p68_hyperp - 1)) / 2).values
o = np.argsort(abs(v))
sc = ax.scatter(df.lon.values[o], df.lat.values[o], c=v[o], s=7, cmap="RdBu", vmin=-0.5, vmax=0.5, transform=ccrs.PlateCarree(), lw=0)
plt.colorbar(sc, ax=ax, shrink=0.75, extend="both", label="blue: HYPER-P volume closer to observed")
ax = fig.add_subplot(1, 2, 2, projection=proj); base(ax, "Variability: |alpha-1| EMO-1 minus |alpha-1| HYPER-P (mean p61, p68)")
v = ((abs(df.alpha_p61_emo - 1) - abs(df.alpha_p61_hyperp - 1) + abs(df.alpha_p68_emo - 1) - abs(df.alpha_p68_hyperp - 1)) / 2).values
o = np.argsort(abs(v))
sc = ax.scatter(df.lon.values[o], df.lat.values[o], c=v[o], s=7, cmap="RdBu", vmin=-0.5, vmax=0.5, transform=ccrs.PlateCarree(), lw=0)
plt.colorbar(sc, ax=ax, shrink=0.75, extend="both", label="blue: HYPER-P variability closer to observed")
fig.savefig(f"{A}/fig/map_why_beta_alpha.png", dpi=150, bbox_inches="tight"); plt.close(fig)

fig, axs = plt.subplots(1, 2, figsize=(13, 4.5), sharey=True)
for ax, p in zip(axs, ("p61", "p68")):
    data = [df[f"kge_{p}_emo"], df[f"kge_{p}_hyperp"], df[f"kge_{p}_ens"]]
    ax.boxplot(data, labels=["EMO-1", "HYPER-P", "mean of both"], showfliers=False)
    ax.set_title(f"parameters {p}, {Y0}-{Y1}"); ax.axhline(0, c="k", lw=0.5); ax.set_ylabel("KGE")
fig.savefig(f"{A}/fig/box_kge_ensemble.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---------- part B: drivers
D = DRV
if not all(os.path.exists(f"{D}/{f}.npz") for f in ("pre_tavg", "pet", "dem")):
    say("\n(drivers not ready: part B skipped)")
    raise SystemExit
def load_sum(name):
    a = dict(np.load(f"{D}/{name}.npz"))
    if os.path.exists(f"{D}/{name}_2007.npz"):        # add 2007 so the drivers cover 2007-2022 like the metrics
        b = np.load(f"{D}/{name}_2007.npz")
        a = {k: a[k] + b[k] for k in a}
    else:
        say(f"note: {name}_2007.npz missing, drivers cover 2008-2022")
    return a


pt, pe, dm_ = load_sum("pre_tavg"), load_sum("pet"), np.load(f"{D}/dem.npz")
ny = (5844 - 365) / 365.25
z = {"PE": pt["pre_E"], "PH": pt["pre_H"], "SE": pt["pre_E_snow"], "SH": pt["pre_H_snow"], "T": pt["tavg"], "PET": pe["pet"],
     "zs": dm_["s"], "hi": dm_["hi"]}
wz = {"PE": pt["pre_E_w"], "PH": pt["pre_H_w"], "SE": pt["pre_E_w"], "SH": pt["pre_H_w"], "T": pt["tavg_w"], "PET": pe["pet_w"],
      "zs": dm_["w"], "hi": dm_["w"]}
# upstream totals through the gauge tree (children before parents)
depth = np.zeros(len(ids), int)
for k in range(len(ids)):
    x = k
    while parent[x] >= 0:
        x = parent[x]; depth[k] += 1
up = {key: z[key].copy() for key in z}
upw = {key: wz[key].copy() for key in wz}
for k in np.argsort(-depth):
    if parent[k] >= 0:
        for key in z:
            up[key][parent[k]] += up[key][k]; upw[key][parent[k]] += upw[key][k]
mean = {key: up[key] / np.maximum(upw[key], 1e-9) for key in z}
cat = pd.DataFrame({"P_E": mean["PE"] * 365.25, "P_H": mean["PH"] * 365.25, "snow_E": up["SE"] / np.maximum(up["PE"], 1e-9),
                    "snow_H": up["SH"] / np.maximum(up["PH"], 1e-9), "T": mean["T"], "PET": mean["PET"] * 365.25,
                    "elev": mean["zs"], "frac_above_1000m": mean["hi"]}, index=ids)
# area check: relative areas through the tree (weights = cos-lat cell counts) vs SCC area
chk = {}
for line in open(f"{R}/network_ds3/output_network/check_gauge_scc.out"):
    p_ = line.split()
    if len(p_) == 3:
        try: chk[int(p_[0])] = float(p_[2])
        except ValueError: pass
a_rel = upw["zs"]
a_scc = np.array([chk.get(g, np.nan) for g in ids])
fac = np.nanmedian(a_scc / a_rel)
say(f"\ntree check: upstream L0 area vs SCC area, |rel diff| median {np.nanmedian(abs(a_rel * fac / a_scc - 1)):.1e}, "
    f"> 1%: {int((abs(a_rel * fac / a_scc - 1) > 0.01).sum())}")
cat["area_tree_km2"] = a_rel * fac
cat.to_csv(f"{A}/gauge_catchment_drivers.csv")
df = df.join(cat, how="left")
df["P_ratio_H_E"] = df.P_H / df.P_E
qobs_mm = np.array([np.nanmean(OBS[:, k]) for k in df.k]) * 86400 * 365.25 / (df.area_tree_km2.values * 1e6) * 1e3
df["Qobs_mm"] = qobs_mm
df["RC_E"], df["RC_H"] = df.Qobs_mm / df.P_E, df.Qobs_mm / df.P_H
df["aridity"] = df.PET / ((df.P_E + df.P_H) / 2)
df["snow"] = (df.snow_E + df.snow_H) / 2

say("\n== Drivers per class (medians)")
say(df.groupby("cls")[["P_E", "P_H", "P_ratio_H_E", "RC_E", "RC_H", "snow", "aridity", "elev", "frac_above_1000m", "T"]]
    .median().to_string(float_format=lambda v: f"{v:.2f}"))
say("\n== Water-balance check without the model: observed runoff / catchment precipitation")
for c in ("E", "H"):
    rc = df[f"RC_{c}"]
    say(f"P {'EMO-1' if c == 'E' else 'HYPER-P'}: median {rc.median():.2f}; Qobs > P at {(rc > 1).mean():.1%} of gauges, "
        f"Qobs > 0.9 P at {(rc > 0.9).mean():.1%} (physically implausible: P too low)")
say("rho(dKGE, log P ratio H/E): p61 %.2f, p68 %.2f" % (
    df[["dkge_p61"]].assign(x=np.log(df.P_ratio_H_E)).corr(method="spearman").iloc[0, 1],
    df[["dkge_p68"]].assign(x=np.log(df.P_ratio_H_E)).corr(method="spearman").iloc[0, 1]))
for v in ("snow", "aridity", "elev", "lat", "area", "RC_E"):
    say(f"Spearman rho(mean dKGE, {v}) = {pd.Series((df.dkge_p61 + df.dkge_p68) / 2).corr(df[v], method='spearman'):+.2f}")

say("\n== By snowfall fraction and by aridity (median dKGE, share of robust winners)")
df["snow_cl"] = pd.cut(df.snow, [-0.01, 0.05, 0.15, 0.3, 1], labels=["<5%", "5-15%", "15-30%", ">30%"])
df["arid_cl"] = pd.cut(df.aridity, [0, 0.5, 0.8, 1.2, 10], labels=["<0.5 (wet)", "0.5-0.8", "0.8-1.2", ">1.2 (dry)"])
df["rcE_cl"] = pd.cut(df.RC_E, [0, 0.3, 0.6, 0.9, 10], labels=["<0.3", "0.3-0.6", "0.6-0.9", ">0.9"])
for colc in ("snow_cl", "arid_cl", "rcE_cl"):
    say(df.groupby(colc, observed=True).agg(n=("cls", "size"), dKGE_p61=("dkge_p61", "median"), dKGE_p68=("dkge_p68", "median"),
        H=("cls", lambda s: (s == "HYPER-P").mean()), E=("cls", lambda s: (s == "EMO-1").mean())).to_string(float_format=lambda v: f"{v:.2f}"))

from sklearn.tree import DecisionTreeClassifier, export_text
from sklearn.model_selection import GroupKFold, cross_val_score
w = df[df.cls.isin(["HYPER-P", "EMO-1"])].dropna(subset=["snow", "aridity", "elev", "P_ratio_H_E", "RC_E"])
X = w[["snow", "aridity", "elev", "lat", "P_ratio_H_E", "RC_E"]].assign(log_area=np.log10(w.area))
y = (w.cls == "HYPER-P").astype(int)
tree = DecisionTreeClassifier(max_depth=3, min_samples_leaf=40, random_state=0).fit(X, y)
cv = cross_val_score(DecisionTreeClassifier(max_depth=3, min_samples_leaf=40, random_state=0), X, y, groups=w.root, cv=GroupKFold(5))
say(f"\n== Decision tree for the robust winner (1 = HYPER-P), n {len(w)}, accuracy grouped 5-fold CV {cv.mean():.2f} "
    f"(majority class {max(y.mean(), 1 - y.mean()):.2f})")
say(export_text(tree, feature_names=list(X.columns), decimals=2))
df.to_csv(f"{A}/gauge_metrics_full.csv")

fig, axs = plt.subplots(1, 3, figsize=(16, 4.5))
dmean = (df.dkge_p61 + df.dkge_p68) / 2
for ax, (v, lab, lg) in zip(axs, [("P_ratio_H_E", "P HYPER-P / P EMO-1 (catchment, 2007-2022)", True),
                                  ("snow", "snowfall fraction", False), ("RC_E", "Qobs / P EMO-1", False)]):
    ax.scatter(df[v], dmean, s=5, c=[col[c] for c in df.cls], lw=0)
    ax.axhline(0, c="k", lw=0.5); ax.set_xlabel(lab); ax.set_ylabel("dKGE (H - E), mean p61/p68"); ax.set_ylim(-1, 1)
    if lg: ax.set_xscale("log")
    if v == "RC_E": ax.axvline(1, c="k", ls=":", lw=0.8); ax.set_xlim(0, 2)
fig.savefig(f"{A}/fig/scatter_drivers.png", dpi=150, bbox_inches="tight"); plt.close(fig)

fig = plt.figure(figsize=(15, 7.5))
ax = fig.add_subplot(1, 2, 1, projection=proj); base(ax, "Catchment precipitation, HYPER-P / EMO-1 (2007-2022)")
o = np.argsort(abs(np.log(df.P_ratio_H_E.values)))
sc = ax.scatter(df.lon.values[o], df.lat.values[o], c=df.P_ratio_H_E.values[o], s=7, cmap="BrBG",
                norm=matplotlib.colors.LogNorm(0.6, 1.67), transform=ccrs.PlateCarree(), lw=0)
plt.colorbar(sc, ax=ax, shrink=0.75, extend="both", label="ratio (green: HYPER-P wetter)")
ax = fig.add_subplot(1, 2, 2, projection=proj); base(ax, "Observed runoff / EMO-1 precipitation")
sc = ax.scatter(df.lon, df.lat, c=df.RC_E, s=7, cmap="viridis", vmin=0, vmax=1.2, transform=ccrs.PlateCarree(), lw=0)
plt.colorbar(sc, ax=ax, shrink=0.75, extend="max", label="runoff coefficient (> 1: precipitation too low)")
fig.savefig(f"{A}/fig/map_precip_ratio_rc.png", dpi=150, bbox_inches="tight"); plt.close(fig)
say("figures in", f"{A}/fig")
