"""
Reading the AmeriFlux data of the Mer Bleue bog tower (site CA-Mer).

Two products are used:
  FLUXNET (FLUXNET-1F, v1.3_r1, 1998-2020): gap-filled and partitioned fluxes, daily (DD)
      and yearly (YY) files. NEE_VUT_REF, GPP_NT_VUT_REF and RECO_NT_VUT_REF in
      gC m-2 d-1 (DD) or gC m-2 yr-1 (YY); meteorology gap-filled with ERA5 (_F).
  BASE (v2-5): half-hourly data as submitted by the site team. It contains variables that the
      FLUXNET product does not have: the water table depth (WTD, m, negative below the
      surface) and the turbulence statistics needed by the footprint model
      (USTAR, WS, WD, V_SIGMA, MO_LENGTH).

Missing values are coded as -9999 in both products.
"""

import numpy as np
import pandas as pd

GROWING_SEASON = (5, 9)                 # May to September
SUMMER = (6, 8)                         # June to August, for the water table


def read_fluxnet(path):
    """FLUXNET DD or YY file -> DataFrame indexed by date (DD) or year (YY)."""
    df = pd.read_csv(path, na_values=-9999)
    ts = df.pop("TIMESTAMP").astype(str)
    if ts.str.len().iloc[0] == 4:
        df.index = ts.astype(int).rename("year")
    else:
        df.index = pd.to_datetime(ts, format="%Y%m%d").rename("date")
    return df


def read_base(path, columns):
    """BASE half-hourly file -> DataFrame indexed by the middle of each half-hour."""
    df = pd.read_csv(path, skiprows=2, na_values=-9999, usecols=["TIMESTAMP_START"] + list(columns))
    t = pd.to_datetime(df.pop("TIMESTAMP_START").astype(str), format="%Y%m%d%H%M")
    df.index = (t + pd.Timedelta(minutes=15)).rename("time")
    return df


def daily_wtd(base, min_halfhours=24):
    """Daily mean water table depth [m]; days with fewer than min_halfhours values are NaN."""
    g = base["WTD"].resample("D")
    w = g.mean()
    w[g.count() < min_halfhours] = np.nan
    return w.rename("WTD")


def in_months(index, months):
    m = index.month
    return (m >= months[0]) & (m <= months[1])


def annual_table(dd, yy, wtd):
    """
    One row per year with the annual fluxes (YY file), growing-season sums and means of the
    daily data, and the summer mean water table.
    """
    gs = dd[in_months(dd.index, GROWING_SEASON)]
    g = gs.groupby(gs.index.year)
    sw = wtd[in_months(wtd.index, SUMMER)]
    sg = sw.groupby(sw.index.year)
    out = pd.DataFrame({
        "NEE": yy["NEE_VUT_REF"],
        "GPP": yy["GPP_NT_VUT_REF"],
        "RECO": yy["RECO_NT_VUT_REF"],
        "NEE_QC": yy["NEE_VUT_REF_QC"],
        "NEE_gs": g["NEE_VUT_REF"].sum(),
        "GPP_gs": g["GPP_NT_VUT_REF"].sum(),
        "RECO_gs": g["RECO_NT_VUT_REF"].sum(),
        "TA_gs": g["TA_F"].mean(),
        "VPD_gs": g["VPD_F"].mean(),
        "P_gs": g["P_F"].sum(),
        "SW_gs": g["SW_IN_F"].mean(),
        "WTD_jja": sg.mean(),
        "WTD_jja_min": sg.min(),
        "WTD_days": sg.count(),
    })
    out.index.name = "year"
    return out


def composite_means(daily, starts, length=16):
    """
    Mean of daily values over windows [start, start + length) for each start date.
    Used to match the 16-day MODIS composites. Returns NaN if fewer than half of the days
    in a window have data.
    """
    daily = daily.sort_index()
    out = np.full((len(starts), daily.shape[1]), np.nan)
    for i, s in enumerate(pd.to_datetime(starts)):
        w = daily.loc[s:s + pd.Timedelta(days=length - 1)]
        ok = w.notna().sum() >= length / 2
        out[i] = np.where(ok, w.mean(), np.nan)
    return pd.DataFrame(out, index=pd.to_datetime(starts), columns=daily.columns)


def solar_elevation(time_lst, lat, lon, utc_offset=-5.0):
    """
    Approximate solar elevation [deg] for local standard time stamps (AmeriFlux uses local
    standard time; UTC-5 at Mer Bleue). Accuracy about 0.5 deg, enough to separate day and night.
    """
    t = pd.DatetimeIndex(time_lst)
    doy = t.dayofyear.values
    hour = t.hour.values + t.minute.values / 60.0
    g = 2 * np.pi / 365.0 * (doy - 1 + (hour - 12) / 24)
    decl = (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g)
            + 0.000907 * np.sin(2 * g) - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))
    eqt = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g)
                    - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))          # minutes
    solar_time = hour + (eqt + 4 * lon - 60 * utc_offset) / 60.0
    ha = np.deg2rad(15 * (solar_time - 12))
    phi = np.deg2rad(lat)
    s = np.sin(phi) * np.sin(decl) + np.cos(phi) * np.cos(decl) * np.cos(ha)
    return np.rad2deg(np.arcsin(np.clip(s, -1, 1)))
