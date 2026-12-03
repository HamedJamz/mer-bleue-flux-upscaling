"""Checks of the footprint model, the MODIS geometry and the flux helpers (run: python -m pytest)."""

import os
import sys

import numpy as np
import pandas as pd
from scipy.integrate import quad

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import flux          # noqa: E402
import footprint as fp  # noqa: E402
import modis         # noqa: E402

ZM, H = 2.83, 1000.0


# ---------------- footprint (Kljun et al. 2015)

def test_universal_footprint_integrates_to_one():
    total, _ = quad(lambda x: fp.fstar_y(np.array([x]))[0], fp.D, 5000, limit=500)
    assert abs(total - 1.0) < 0.005


def test_peak_location_matches_paper():
    xs = np.linspace(0.2, 5, 20001)
    assert abs(xs[np.argmax(fp.fstar_y(xs))] - 0.87) < 0.01
    assert abs(fp.xstar_peak() - 0.87) < 0.01


def test_fraction_distance_contains_that_fraction():
    for r in (0.5, 0.8, 0.9):
        xr = fp.xstar_fraction(r)
        inside, _ = quad(lambda x: fp.fstar_y(np.array([x]))[0], fp.D, xr, limit=500)
        assert abs(inside - r) < 0.01


def test_2d_footprint_sums_to_crosswind_integrated():
    """The 2-D footprint on a grid holds the same flux fraction as the 1-D form up to its edge."""
    e1 = np.arange(-400, 400, 1.0) + 0.5
    east, north = np.meshgrid(e1, -e1)
    f = fp.footprint_2d(east, north, 270.0, ZM, H, 2.5, 0.3, 0.7, -40.0)[0]
    lx = fp.scale_length(ZM, H, 2.5, 0.3)
    expected, _ = quad(lambda x: fp.fstar_y(np.array([x]))[0], fp.D, 400 / lx, limit=500)
    assert abs(f.sum() - expected) < 0.005


def test_footprint_points_upwind():
    e1 = np.arange(-300, 300, 5.0) + 2.5
    east, north = np.meshgrid(e1, -e1)
    f = fp.footprint_2d(east, north, 270.0, ZM, H, 2.5, 0.3, 0.7, -40.0)[0]   # wind from the west
    assert f[east < 0].sum() > 0.99 * f.sum()
    f = fp.footprint_2d(east, north, 0.0, ZM, H, 2.5, 0.3, 0.7, -40.0)[0]     # wind from the north
    assert f[north > 0].sum() > 0.99 * f.sum()


def test_stable_footprint_longer_than_unstable():
    lx_u = fp.scale_length(ZM, H, 2.0, 0.35)
    lx_s = fp.scale_length(ZM, H, 2.0, 0.12)
    assert lx_s > 2 * lx_u


def test_validity_limits():
    ok = fp.valid(ZM, H, np.array([2, 2, 2, 2.0]), np.array([0.3, 0.05, 0.3, 0.3]),
                  np.array([0.5, 0.5, 0.5, 0.5]), np.array([-50, -50, -0.1, 100.0]))
    assert ok.tolist() == [True, False, False, True]


# ---------------- MODIS sinusoidal geometry

META = {"xllcorner": "-5900055.79", "yllcorner": "5044548.90", "cellsize": 231.656358264,
        "nrows": 41, "ncols": 41}


def test_projection_round_trip():
    lat, lon = 45.4094, -75.5186
    x, y = modis.latlon_to_sin(lat, lon)
    la, lo = modis.sin_to_latlon(x, y)
    assert abs(la - lat) < 1e-9 and abs(lo - lon) < 1e-9


def test_tower_in_centre_pixel():
    g = modis.Grid(META)
    assert g.tower_pixel() == (20, 20)
    e, n = g.centres_local()
    assert np.hypot(e[20, 20], n[20, 20]) < 231.66


def test_grid_shear_at_mer_bleue():
    """One pixel north moves |lon| sin(lat) = 0.94 pixel widths west on the ground (sheared grid)."""
    g = modis.Grid(META)
    e, n = g.centres_local()
    de, dn = e[19, 20] - e[20, 20], n[19, 20] - n[20, 20]
    assert abs(dn - 231.66) < 1
    lat = np.deg2rad(45.4094)
    assert de < 0
    assert abs(abs(de) / dn - abs(np.deg2rad(-75.5186)) * np.sin(lat)) < 0.01


def test_index_of_local_hits_its_own_centres():
    g = modis.Grid(META)
    e, n = g.centres_local()
    i, j = g.index_of_local(e, n)
    rows, cols = np.indices(g.shape)
    assert (i == rows).all() and (j == cols).all()


def test_weighted_series_renormalises_missing_pixels():
    arr = np.ones((2, 2, 2))
    arr[1, 0, 0] = np.nan
    w = np.array([[0.4, 0.2], [0.2, 0.2]])
    out, cov = modis.weighted_series(arr, w, min_cover=0.5)
    assert np.allclose(out, 1.0) and np.allclose(cov, [1.0, 0.6])
    out, _ = modis.weighted_series(arr, w, min_cover=0.7)
    assert np.isnan(out[1])


# ---------------- flux helpers

def test_composite_means():
    idx = pd.date_range("2010-01-01", periods=40, freq="D")
    d = pd.DataFrame({"a": np.arange(40.0)}, index=idx)
    c = flux.composite_means(d, ["2010-01-01", "2010-01-17"])
    assert np.allclose(c["a"].values, [7.5, 23.5])
    d.iloc[:10] = np.nan
    assert np.isnan(flux.composite_means(d, ["2010-01-01"])["a"].iloc[0])


def test_solar_noon_and_elevation():
    t = pd.date_range("2010-06-21 00:15", "2010-06-21 23:45", freq="30min")
    e = flux.solar_elevation(t, 45.4094, -75.5186)
    assert 67 < e.max() < 69                        # 90 - 45.4 + 23.4
    assert t[e.argmax()].hour == 12
