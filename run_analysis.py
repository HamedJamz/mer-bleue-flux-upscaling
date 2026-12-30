"""
Step 2 - Analysis and figures.

Question: can MODIS data at the tower follow the year-to-year carbon balance of the Mer Bleue
bog, and how much does that depend on which pixels are used to represent the tower?

Usage (after src/preprocess.py):
  python run_analysis.py
"""

import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import signal, stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import flux          # noqa: E402
import footprint as fp  # noqa: E402
import modis         # noqa: E402
import plots         # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
PROC = os.path.join(ROOT, "data", "processed")
RAW_MODIS = os.path.join(ROOT, "data", "raw", "modis")
FIG = os.path.join(ROOT, "figures")
RES = os.path.join(ROOT, "results")

YEARS = range(2000, 2021)        # MODIS Terra and the FLUXNET record overlap
STEP_YEAR = 2004                 # first year after the step in partitioned GPP and RECO
N_DRY = 7                        # driest third of the 21 years, by summer water table
N_BOOT = 5000
RNG = np.random.default_rng(42)


# ---------------------------------------------------------------- statistics helpers

def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    r, p = stats.pearsonr(x[m], y[m])
    return float(r), float(p), int(m.sum())


def boot_r(x, y, n=N_BOOT):
    """95 % bootstrap interval of Pearson r (resampling years)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    idx = RNG.integers(0, len(x), size=(n, len(x)))
    xs, ys = x[idx], y[idx]
    xs = xs - xs.mean(1, keepdims=True)
    ys = ys - ys.mean(1, keepdims=True)
    r = (xs * ys).sum(1) / np.sqrt((xs ** 2).sum(1) * (ys ** 2).sum(1))
    return [float(v) for v in np.nanpercentile(r, [2.5, 97.5])]


def loyo(X, y):
    """Leave-one-year-out predictions of an ordinary least-squares model with intercept."""
    X = np.column_stack([np.ones(len(y))] + ([X] if X is not None else []))
    pred = np.empty(len(y))
    for i in range(len(y)):
        m = np.arange(len(y)) != i
        b = np.linalg.lstsq(X[m], y[m], rcond=None)[0]
        pred[i] = X[i] @ b
    return pred


def boot_delta_r(x1, x2, y, n=N_BOOT):
    """r(x1, y) - r(x2, y) with its 95 % interval; both use the same resampled years."""
    rng = np.random.default_rng(1)
    x1, x2, y = (np.asarray(v, float) for v in (x1, x2, y))
    idx = rng.integers(0, len(y), size=(n, len(y)))

    def r(x):
        a = x[idx] - x[idx].mean(1, keepdims=True)
        b = y[idx] - y[idx].mean(1, keepdims=True)
        return (a * b).sum(1) / np.sqrt((a ** 2).sum(1) * (b ** 2).sum(1))

    lo, hi = np.percentile(r(x1) - r(x2), [2.5, 97.5])
    return {"delta_r": float(np.corrcoef(x1, y)[0, 1] - np.corrcoef(x2, y)[0, 1]), "ci": [float(lo), float(hi)]}


def block_cv_rmse(x, y, length):
    """RMSE when blocks of `length` consecutive years are left out (length 1 = loyo)."""
    X = np.ones((len(y), 1)) if x is None else np.column_stack([np.ones(len(y)), x])
    pred = np.empty(len(y))
    for start in range(0, len(y), length):
        test = np.zeros(len(y), dtype=bool)
        test[start:start + length] = True
        pred[test] = X[test] @ np.linalg.lstsq(X[~test], y[~test], rcond=None)[0]
    return float(np.sqrt(np.mean((pred - y) ** 2)))


def skill(pred, obs, dry):
    e = pred - obs
    return {
        "rmse": float(np.sqrt(np.mean(e ** 2))),
        "r": float(np.corrcoef(pred, obs)[0, 1]),
        "bias_dry": float(e[dry].mean()),
        "bias_other": float(e[~dry].mean()),
        "rmse_dry": float(np.sqrt(np.mean(e[dry] ** 2))),
    }


# ---------------------------------------------------------------- main

def main():
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(RES, exist_ok=True)
    summary = {}

    annual = pd.read_csv(os.path.join(PROC, "annual.csv"), index_col=0)
    daily = pd.read_csv(os.path.join(PROC, "daily.csv"), index_col=0, parse_dates=True)
    fpz = np.load(os.path.join(PROC, "footprint_climatology.npz"))
    gz = np.load(os.path.join(PROC, "modis_grids.npz"))
    names = [str(n) for n in gz["window_names"]]
    weights = dict(zip(names, gz["window_weights"]))
    dates, bands, grid = modis.read_mod13q1(os.path.join(RAW_MODIS, "mer_modis_MOD13Q1_pack.json"))

    # ---------------- 1. the tower record
    a = annual.loc[1999:2020]
    early, late = a.loc[:STEP_YEAR - 1], a.loc[STEP_YEAR:]
    step = {}
    for v in ("GPP", "RECO", "NEE"):
        t = stats.ttest_ind(late[v], early[v], equal_var=False)
        step[v] = {"mean_1999_2003": float(early[v].mean()), "mean_2004_2020": float(late[v].mean()),
                   "difference": float(late[v].mean() - early[v].mean()), "p_welch": float(t.pvalue)}
    summary["step_2004"] = step
    drivers = {}
    for v in ("WTD_jja", "TA_gs", "VPD_gs", "P_gs", "SW_gs"):
        r, p, n = pearson(a[v], a["NEE"])
        drivers[v] = {"r_with_annual_NEE": r, "p": p, "n": n}
    summary["annual_NEE_drivers_1999_2020"] = drivers

    # ---------------- 2. footprint
    f, east, north, res = fpz["f_all"], fpz["east"], fpz["north"], float(fpz["res"])
    dist = np.hypot(east, north)
    fpstats = {"zm_m": float(fpz["zm"]), "blh_assumed_m": float(fpz["h"]),
               "halfhours_used": int(fpz["n_halfhours"].sum())}
    for q in (0.5, 0.8, 0.9):
        lev = fp.source_area_level(f, q)
        fpstats[f"source_area_{int(q * 100)}_max_distance_m"] = float(dist[f >= lev].max())
        fpstats[f"source_area_{int(q * 100)}_ha"] = float((f >= lev).sum() * res ** 2 / 1e4)
    wfp = weights["footprint"] / weights["footprint"].sum()
    fpstats["weight_in_tower_pixel"] = float(wfp[grid.tower_pixel()])
    fpstats["weight_in_two_largest_pixels"] = float(np.sort(wfp.ravel())[-2:].sum())
    fpstats["pixels_with_weight_over_1pct"] = int((wfp > 0.01).sum())
    summary["footprint"] = fpstats

    # land cover inside each window (IGBP classes of the 500 m mode map, moved to 250 m)
    lc_mode = gz["lc_mode"]
    lc_grid = _lc_grid(RAW_MODIS)
    e250, n250 = grid.centres_local()
    i5, j5 = lc_grid.index_of_local(e250, n250)
    lc250 = np.where(i5 >= 0, lc_mode[np.clip(i5, 0, None), np.clip(j5, 0, None)], -1)
    groups = plots.LC_GROUPS
    comp_lc = {}
    for k, w in weights.items():
        w = w / w.sum()
        comp_lc[k] = {g: float(w[np.isin(lc250, cls)].sum()) for g, cls in groups.items()}
    summary["land_cover_share_by_window"] = comp_lc

    # ---------------- 3. MODIS series for every window, matched to 16-day tower means
    comp = flux.composite_means(daily, dates)
    for k, w in weights.items():
        for b in ("EVI", "NDVI", "NDMI7", "STR"):
            comp[f"{b}|{k}"] = modis.weighted_series(bands[b], w)[0]
    # sensitivity: each year's own footprint (2004-2020), climatology before
    yr_fp = dict(zip(fpz["years"].tolist(), gz["w_fp_year"]))
    for b in ("EVI", "NDMI7"):
        s = comp[f"{b}|footprint"].copy()
        for y, w in yr_fp.items():
            m = comp.index.year == y
            s[m] = modis.weighted_series(bands[b][m], w)[0]
        comp[f"{b}|footprint (own year)"] = s
    comp.round(5).to_csv(os.path.join(RES, "composites_16day.csv"))

    gs = comp[flux.in_months(comp.index, flux.GROWING_SEASON) & comp.index.year.isin(list(YEARS))]
    yr = gs.groupby(gs.index.year).mean()
    yr.index.name = "year"
    ann = annual.loc[list(YEARS)]
    dry = (ann["WTD_jja"].rank(method="first") <= N_DRY).values
    summary["dry_years"] = [int(y) for y in ann.index[dry]]
    summary["n_composites_growing_season"] = int(gs["EVI|footprint"].notna().sum())

    order = names + ["footprint (own year)"]
    scale = {}
    for k in order:
        evi = gs[f"EVI|{k}"]
        r_seas, _, n_seas = pearson(evi * gs["SW_IN_F"], gs["GPP_NT_VUT_REF"])
        r_nee, p_nee, _ = pearson(yr[f"EVI|{k}"], ann["NEE"])
        r_ndmi, p_ndmi, _ = pearson(yr[f"NDMI7|{k}"], ann["NEE"])
        row = {"r_16day_GPP_vs_EVIxSW": r_seas, "n_16day": n_seas,
               "r_annual_NEE_vs_EVI": r_nee, "p_annual_NEE_vs_EVI": p_nee,
               "ci_annual_NEE_vs_EVI": boot_r(yr[f"EVI|{k}"], ann["NEE"]),
               "r_annual_NEE_vs_NDMI7": r_ndmi, "p_annual_NEE_vs_NDMI7": p_ndmi,
               "ci_annual_NEE_vs_NDMI7": boot_r(yr[f"NDMI7|{k}"], ann["NEE"])}
        if k in names:
            r_str, p_str, _ = pearson(yr[f"STR|{k}"], ann["WTD_jja"])
            row.update({"r_annual_WTD_vs_STR": r_str, "p_annual_WTD_vs_STR": p_str,
                        "ci_annual_WTD_vs_STR": boot_r(yr[f"STR|{k}"], ann["WTD_jja"])})
        scale[k] = row
    summary["scale"] = scale

    # robustness of the annual NEE-EVI relation: linear trends removed, rank correlation,
    # and without the two years of weakest uptake (2016, 2020)
    robust, years = {}, ann.index.values
    for k in names:
        x, y = yr[f"EVI|{k}"].values, ann["NEE"].values
        keep = ~np.isin(years, [2016, 2020])
        robust[k] = {"r_detrended": float(np.corrcoef(signal.detrend(x), signal.detrend(y))[0, 1]),
                     "spearman": float(stats.spearmanr(x, y)[0]),
                     "r_without_2016_2020": float(np.corrcoef(x[keep], y[keep])[0, 1]),
                     "EVI_trend_per_decade": float(np.polyfit(years, x, 1)[0] * 10)}
    tr = stats.linregress(years, ann["NEE"].values)
    summary["annual_NEE_vs_EVI_robustness"] = robust
    summary["annual_NEE_trend_2000_2020"] = {"slope_gC_m2_yr_per_yr": float(tr.slope), "p": float(tr.pvalue)}

    # ---------------- 4. leave-one-year-out models of annual NEE
    y_nee = ann["NEE"].values
    base_mean = skill(loyo(None, y_nee), y_nee, dry)
    base_mean["r"] = None        # leave-one-out means are anti-correlated with the data by construction
    models = {"mean only (no predictor)": base_mean,
              "water table (tower)": skill(loyo(ann[["WTD_jja"]].values, y_nee), y_nee, dry)}
    preds = {}
    for k in names:
        for label, cols in (("EVI", ["EVI"]), ("NDMI7", ["NDMI7"]), ("EVI + NDMI7", ["EVI", "NDMI7"])):
            p = loyo(yr[[f"{c}|{k}" for c in cols]].values, y_nee)
            models[f"{label} | {k}"] = skill(p, y_nee, dry)
            preds[f"{label} | {k}"] = p
    summary["loyo_annual_NEE"] = models
    # same models for growing-season NEE (May-September), as a check
    y_gs = ann["NEE_gs"].values
    summary["loyo_growing_season_NEE"] = {
        f"{label} | {k}": skill(loyo(yr[[f"{c}|{k}" for c in cols]].values, y_gs), y_gs, dry)
        for k in names for label, cols in (("EVI", ["EVI"]), ("EVI + NDMI7", ["EVI", "NDMI7"]))}

    # ---------------- 5. how robust are the comparisons?
    evi_fp = yr["EVI|footprint"].values
    summary["window_coverage"] = dict(zip(gz["coverage_names"].tolist(), gz["coverage"].tolist()))
    summary["r_footprint_minus_window"] = {
        k: boot_delta_r(evi_fp, yr[f"EVI|{k}"].values, y_nee) for k in names if k != "footprint"}
    summary["block_cv_rmse"] = {
        f"{length}-year blocks": {"mean only": block_cv_rmse(None, y_nee, length),
                                  **{k: block_cv_rmse(yr[f"EVI|{k}"].values, y_nee, length) for k in names}}
        for length in (1, 3, 7)}
    rank = ann["WTD_jja"].rank(method="first").values
    err = {"mean only": loyo(None, y_nee) - y_nee, "EVI": preds["EVI | footprint"] - y_nee,
           "NDMI7": preds["NDMI7 | footprint"] - y_nee}
    summary["dry_year_bias_by_number_of_dry_years"] = {
        str(n): {k: float(e[rank <= n].mean()) for k, e in err.items()} for n in range(5, 11)}
    diff = (err["NDMI7"] - err["EVI"])[dry]
    pick = np.random.default_rng(2).integers(0, len(diff), size=(N_BOOT, len(diff)))
    summary["dry_year_bias_NDMI7_minus_EVI"] = {
        "difference": float(diff.mean()), "ci": [float(v) for v in np.percentile(diff[pick].mean(1), [2.5, 97.5])]}

    table = pd.DataFrame({"NEE_obs": y_nee, "WTD_jja": ann["WTD_jja"].values, "dry": dry,
                          **{f"pred {k}": v for k, v in preds.items()}}, index=ann.index)
    table.round(2).to_csv(os.path.join(RES, "annual_NEE_predictions.csv"))
    pd.concat([ann, yr[[c for c in yr.columns if "|" in c]]], axis=1).round(4).to_csv(
        os.path.join(RES, "annual_table.csv"))

    # ---------------- 6. figures
    plots.fig_tower_record(annual.loc[1999:2020], STEP_YEAR, summary, os.path.join(FIG, "fig1_tower_record.png"))
    plots.fig_footprint(fpz, gz, grid, lc_grid, weights, summary, os.path.join(FIG, "fig2_footprint_and_windows.png"))
    plots.fig_scale(scale, names, summary["window_coverage"], os.path.join(FIG, "fig3_scale_effect.png"))
    plots.fig_loyo(table, summary, os.path.join(FIG, "fig4_annual_NEE_from_MODIS.png"))
    plots.fig_water_table(ann, yr, gs, summary, os.path.join(FIG, "fig5_water_table_vs_STR.png"))

    with open(os.path.join(RES, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print_summary(summary, names)


def _lc_grid(raw_modis):
    with open(os.path.join(raw_modis, "mer_modis_MCD12Q1__LC_Type1.json")) as fh:
        return modis.Grid(json.load(fh)["meta"])


def print_summary(s, names):
    st = s["step_2004"]
    print("Step 2004 (2004-2020 minus 1999-2003): " + ", ".join(
        f"{k} {v['difference']:+.0f} gC/m2/yr (p={v['p_welch']:.3f})" for k, v in st.items()))
    print("Annual NEE drivers:", {k: round(v["r_with_annual_NEE"], 2) for k, v in s["annual_NEE_drivers_1999_2020"].items()})
    f = s["footprint"]
    print(f"Footprint: 80 % within {f['source_area_80_max_distance_m']:.0f} m, 90 % within "
          f"{f['source_area_90_max_distance_m']:.0f} m; tower pixel holds {f['weight_in_tower_pixel']:.0%}")
    print(f"Dry years: {s['dry_years']}")
    print(f"{'window':24s} r16d(GPP)  r(NEE,EVI)  r(NEE,NDMI7)  r(WTD,STR)")
    for k, v in s["scale"].items():
        print(f"{k:24s} {v['r_16day_GPP_vs_EVIxSW']:8.2f}  {v['r_annual_NEE_vs_EVI']:9.2f}  "
              f"{v['r_annual_NEE_vs_NDMI7']:11.2f}  {v.get('r_annual_WTD_vs_STR', float('nan')):9.2f}")
    print("LOYO annual NEE (rmse, r, dry-year bias):")
    for k, v in s["loyo_annual_NEE"].items():
        r = float("nan") if v["r"] is None else v["r"]
        print(f"  {k:36s} {v['rmse']:5.1f} {r:6.2f} {v['bias_dry']:6.1f}")
    print("Share of each disc inside the MODIS subset:", {k: round(v, 3) for k, v in s["window_coverage"].items()})
    print("r(footprint) - r(window), annual NEE vs EVI [95 % interval]:")
    for k, v in s["r_footprint_minus_window"].items():
        print(f"  {k:24s} {v['delta_r']:6.2f}  [{v['ci'][0]:.2f}, {v['ci'][1]:.2f}]")
    print("RMSE with blocks of years left out:")
    for k, v in s["block_cv_rmse"].items():
        print(f"  {k:16s}", {w: round(e, 1) for w, e in v.items()})
    print("Dry-year bias by number of dry years:")
    for k, v in s["dry_year_bias_by_number_of_dry_years"].items():
        print(f"  {k:3s}", {w: round(e, 1) for w, e in v.items()})
    d = s["dry_year_bias_NDMI7_minus_EVI"]
    print(f"NDMI7 minus EVI, 7 dry years: {d['difference']:.1f} [{d['ci'][0]:.1f}, {d['ci'][1]:.1f}]")


if __name__ == "__main__":
    main()
