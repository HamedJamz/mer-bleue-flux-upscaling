"""
Flux footprint of the Mer Bleue eddy covariance tower with the FFP model of Kljun et al. (2015).

Kljun, N., Calanca, P., Rotach, M. W., Schmid, H. P. (2015): A simple two-dimensional
parameterisation for Flux Footprint Prediction (FFP). Geosci. Model Dev. 8, 3695-3713.
doi:10.5194/gmd-8-3695-2015

The model gives, for one half-hour, the weight f(x, y) [m^-2] with which the surface at
distance x upwind and y crosswind of the tower contributes to the measured flux. The
crosswind-integrated footprint has one universal shape in scaled coordinates:

    X* = x / zm * (1 - zm/h) / (k * u / u*)
    F*y(X*) = a (X* - d)^b exp(-c / (X* - d))        a=1.452 b=-1.991 c=1.462 d=0.136

and the crosswind spread is Gaussian with

    sigma*y = ac sqrt(bc X*^2 / (1 + cc X*))          ac=2.17 bc=1.66 cc=20.0
    sigma_y = sigma*y * zm * sigma_v / (ps1 * u*)
    ps1     = min(1, 1e-5 |zm/L|^-1 + p),  p = 0.80 (L <= 0 or |L| >= 5000), 0.55 (stable)

Here the measured mean wind speed u at zm is used (the "umean" option of the FFP code),
so the roughness length is not needed.
"""

import numpy as np

K = 0.4
A, B, C, D = 1.452, -1.991, 1.462, 0.136
AC, BC, CC = 2.17, 1.66, 20.0
OL_NEUTRAL = 5000.0


def scale_length(zm, h, ws, ustar):
    """Real distance [m] per unit of X*."""
    return zm / (1.0 - zm / h) * (K * ws / ustar)


def fstar_y(xstar):
    """Universal crosswind-integrated footprint F*y(X*); zero for X* <= d."""
    xstar = np.asarray(xstar, dtype=float)
    out = np.zeros_like(xstar)
    m = xstar > D
    t = xstar[m] - D
    out[m] = A * t ** B * np.exp(-C / t)
    return out


def xstar_peak():
    """X* of the footprint maximum."""
    return -C / B + D


def xstar_fraction(r):
    """X* upwind of which a fraction 1 - r of the flux originates (r = 0.1 ... 0.9)."""
    return -C / np.log(r) + D


def ps1(zm, ol):
    ol = np.asarray(ol, dtype=float)
    stable = (ol > 0) & (np.abs(ol) < OL_NEUTRAL)
    p = np.where(stable, 0.55, 0.80)
    return np.minimum(1.0, 1e-5 * np.abs(ol / zm) + p)


def sigma_y(x, zm, h, ws, ustar, sigv, ol):
    """Crosswind standard deviation [m] at upwind distance x [m]."""
    xs = np.abs(x) / scale_length(zm, h, ws, ustar)
    sys = AC * np.sqrt(BC * xs ** 2 / (1.0 + CC * xs))
    return sys * zm * sigv / (ps1(zm, ol) * ustar)


def valid(zm, h, ws, ustar, sigv, ol):
    """FFP validity limits (Kljun et al. 2015, sect. 2.5)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = np.isfinite(ws) & np.isfinite(ustar) & np.isfinite(sigv) & np.isfinite(ol)
        ok &= (ustar >= 0.1) & (sigv > 0) & (ws > 0) & (zm / ol >= -15.5) & (zm < h)
    return ok


def footprint_2d(east, north, wd, zm, h, ws, ustar, sigv, ol):
    """
    Footprint weight [m^-2] on points (east, north) [m from the tower] for one or several
    half-hours. wd is the direction the wind comes from (deg from north). Scalars or
    1-D arrays of length n for the meteorology; the result has shape (n, *east.shape).
    """
    met = [np.atleast_1d(np.asarray(v, dtype=float)) for v in (wd, ws, ustar, sigv, ol)]
    wd, ws, ustar, sigv, ol = (v.reshape((-1,) + (1,) * np.ndim(east)) for v in met)
    th = np.deg2rad(wd)
    x = east * np.sin(th) + north * np.cos(th)          # upwind distance
    y = east * np.cos(th) - north * np.sin(th)          # crosswind distance
    lx = scale_length(zm, h, ws, ustar)
    xs = x / lx
    fy = fstar_y(xs) / lx
    with np.errstate(invalid="ignore", divide="ignore"):
        sy = sigma_y(x, zm, h, ws, ustar, sigv, ol)
        g = np.exp(-0.5 * (y / sy) ** 2) / (np.sqrt(2 * np.pi) * sy)
    return np.where(x > 0, fy * np.nan_to_num(g), 0.0)


def climatology(wd, ws, ustar, sigv, ol, zm, h, half_width=1500.0, res=10.0, chunk=200):
    """
    Mean footprint of many half-hours on a square grid centred on the tower.
    Invalid half-hours (FFP limits) are skipped. Returns (east, north, f, n_used) with
    f in m^-2 (its sum times res^2 is the fraction of the flux from inside the grid).
    """
    e1 = np.arange(-half_width + res / 2, half_width, res)
    east, north = np.meshgrid(e1, -e1)
    wd, ws, ustar, sigv, ol = (np.asarray(v, dtype=float) for v in (wd, ws, ustar, sigv, ol))
    ok = valid(zm, h, ws, ustar, sigv, ol) & np.isfinite(wd)
    idx = np.flatnonzero(ok)
    acc = np.zeros_like(east)
    for i0 in range(0, idx.size, chunk):
        j = idx[i0:i0 + chunk]
        acc += footprint_2d(east, north, wd[j], zm, h, ws[j], ustar[j], sigv[j], ol[j]).sum(0)
    return east, north, acc / max(idx.size, 1), idx.size


def source_area_level(f, fraction):
    """Footprint value whose contour encloses the given fraction of the gridded weight."""
    v = np.sort(f.ravel())[::-1]
    c = np.cumsum(v)
    return v[np.searchsorted(c, fraction * c[-1])]
