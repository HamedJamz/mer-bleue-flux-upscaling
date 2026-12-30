"""
Step 1 - Build the processed data used by run_analysis.py from the raw AmeriFlux and MODIS files.

Outputs (data/processed/):
  annual.csv                 yearly fluxes, growing-season drivers and summer water table
  daily.csv                  daily NEE, GPP, RECO, meteorology and water table
  footprint_climatology.npz  mean FFP footprint of daytime growing-season half-hours,
                             all years together and for each year, on a 10 m grid
  modis_grids.npz            MODIS geometry, land cover and pixel weights of each spatial window

Usage:
  python src/preprocess.py RAW_FLUX_DIR RAW_MODIS_DIR OUT_DIR
  python src/preprocess.py --windows-only RAW_MODIS_DIR OUT_DIR

The second form rebuilds only modis_grids.npz from the MODIS files and the footprint
climatology in OUT_DIR. Both are in the repository, so it needs no AmeriFlux download.
"""

import os
import sys

import numpy as np
import pandas as pd

import flux
import footprint as fp
import modis

ZM_SENSOR = 3.0          # eddy covariance height [m] (AmeriFlux BIF)
CANOPY_H = 0.25          # canopy height [m] (AmeriFlux BIF, HEIGHTC)
D_DISPL = 0.67 * CANOPY_H
ZM = ZM_SENSOR - D_DISPL  # measurement height above the displacement height
BLH = 1000.0              # boundary-layer height [m], not measured; zm/h << 1, so its effect is negligible
FP_YEARS = range(2004, 2021)  # MO_LENGTH is available from 2004
FP_HALF_WIDTH, FP_RES = 1000.0, 10.0

FLUXNET = "AMF_CA-Mer_FLUXNET_FLUXMET_{}_1998-2020_v1.3_r1.csv"
BASE = "AMF_CA-Mer_BASE_HH_2-5.csv"


def main(raw_flux, raw_modis, out):
    os.makedirs(out, exist_ok=True)

    # ---- tower data
    dd = flux.read_fluxnet(os.path.join(raw_flux, FLUXNET.format("DD")))
    yy = flux.read_fluxnet(os.path.join(raw_flux, FLUXNET.format("YY")))
    base = flux.read_base(os.path.join(raw_flux, BASE),
                          ["WTD", "USTAR", "WS", "WD", "V_SIGMA", "MO_LENGTH"])
    wtd = flux.daily_wtd(base)

    annual = flux.annual_table(dd, yy, wtd)
    annual.round(4).to_csv(os.path.join(out, "annual.csv"))

    cols = ["NEE_VUT_REF", "NEE_VUT_REF_QC", "GPP_NT_VUT_REF", "GPP_DT_VUT_REF", "RECO_NT_VUT_REF",
            "TA_F", "VPD_F", "P_F", "SW_IN_F", "TS_F_MDS_1", "SWC_F_MDS_1"]
    daily = dd[cols].join(wtd)
    daily.round(4).to_csv(os.path.join(out, "daily.csv"))
    print(f"annual.csv {annual.shape}, daily.csv {daily.shape}")

    # ---- footprint climatology: daytime, May-September
    t = base.index
    sel = (flux.in_months(t, flux.GROWING_SEASON)
           & (flux.solar_elevation(t, modis.TOWER_LAT, modis.TOWER_LON) > 10)
           & t.year.isin(list(FP_YEARS)))
    hh = base[sel]
    clim_years, n_years = [], []
    for y in FP_YEARS:
        h = hh[hh.index.year == y]
        east, north, f, n = fp.climatology(h.WD.values, h.WS.values, h.USTAR.values,
                                           h.V_SIGMA.values, h.MO_LENGTH.values, ZM, BLH,
                                           half_width=FP_HALF_WIDTH, res=FP_RES)
        clim_years.append(f)
        n_years.append(n)
        print(f"footprint {y}: {n} of {len(h)} half-hours valid, "
              f"{f.sum() * FP_RES ** 2:.3f} of the flux inside the grid")
    clim_years = np.array(clim_years)
    n_years = np.array(n_years)
    clim_all = np.tensordot(n_years / n_years.sum(), clim_years, axes=1)
    np.savez_compressed(os.path.join(out, "footprint_climatology.npz"),
                        east=east, north=north, f_all=clim_all, f_year=clim_years,
                        years=np.array(list(FP_YEARS)), n_halfhours=n_years,
                        zm=ZM, h=BLH, res=FP_RES)

    build_windows(raw_modis, out)


def build_windows(raw_modis, out):
    """MODIS geometry, land cover and the pixel weights of every spatial window."""
    fpz = np.load(os.path.join(out, "footprint_climatology.npz"))
    east, north, clim_all, clim_years = fpz["east"], fpz["north"], fpz["f_all"], fpz["f_year"]

    lc_years, lc, lc_grid = modis.read_landcover(os.path.join(raw_modis, "mer_modis_MCD12Q1__LC_Type1.json"))
    dates, bands, grid = modis.read_mod13q1(os.path.join(raw_modis, "mer_modis_MOD13Q1_pack.json"))
    w_fp = modis.weights_from_points(grid, east, north, clim_all * FP_RES ** 2)
    w_fp_year = np.array([modis.weights_from_points(grid, east, north, c * FP_RES ** 2) for c in clim_years])

    # "bog-like" land cover: the connected patch of IGBP savanna / woody savanna (8, 9)
    # around the tower in the land cover map; MCD12Q1 has no wetland (11) pixel here.
    lc_mode = pd.DataFrame(lc.reshape(len(lc_years), -1)).mode().iloc[0].values.reshape(lc_grid.shape)
    bog = connected_patch(np.isin(lc_mode, (8, 9)), lc_grid.tower_pixel())
    w_bog = modis.resample_weights(lc_grid, bog.astype(float), grid)
    e, n = grid.centres_local()
    w_bog[np.hypot(e, n) > 5000] = 0.0

    windows = {
        "footprint": w_fp,
        "tower pixel": modis.single_pixel_weights(grid),
        "1 km": modis.disc_weights(grid, 1000),
        "2 km": modis.disc_weights(grid, 2000),
        "3 km": modis.disc_weights(grid, 3000),
        "5 km": modis.disc_weights(grid, 5000),
        "bog-like land cover": w_bog,
    }
    # The 5 km window (and with it the bog mask, which is cut at 5 km) reaches beyond the
    # sheared 10 km subset. 3 km is the largest whole-kilometre radius that is complete.
    coverage = {f"{r // 1000} km": modis.disc_coverage(grid, r) for r in (1000, 2000, 3000, 5000)}
    gx, gy = grid.centres_sin()
    np.savez_compressed(os.path.join(out, "modis_grids.npz"),
                        window_names=np.array(list(windows)), window_weights=np.array(list(windows.values())),
                        coverage_names=np.array(list(coverage)), coverage=np.array(list(coverage.values())),
                        w_fp_year=w_fp_year, east=e, north=n, sin_x=gx, sin_y=gy,
                        lc_mode=lc_mode, lc_years=lc_years, lc=lc, bog_mask_500m=bog,
                        lc_east=lc_grid.centres_local()[0], lc_north=lc_grid.centres_local()[1])
    print("footprint weight inside the MODIS window:", round(w_fp.sum(), 3))
    print("pixels per window:", {k: int((v > 0).sum()) for k, v in windows.items()})
    print("share of the disc covered:", {k: round(v, 3) for k, v in coverage.items()})


def connected_patch(mask, seed):
    """Pixels of mask 4-connected to the seed pixel."""
    out = np.zeros_like(mask, dtype=bool)
    if not mask[seed]:
        return out
    stack = [seed]
    while stack:
        i, j = stack.pop()
        if out[i, j] or not mask[i, j]:
            continue
        out[i, j] = True
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            a, b = i + di, j + dj
            if 0 <= a < mask.shape[0] and 0 <= b < mask.shape[1]:
                stack.append((a, b))
    return out


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--windows-only":
        build_windows(*sys.argv[2:])
    elif len(sys.argv) == 4:
        main(*sys.argv[1:])
    else:
        sys.exit(__doc__)
