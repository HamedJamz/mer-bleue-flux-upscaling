"""
MODIS data around the Mer Bleue tower, from the ORNL DAAC subsetting service
(MOD13Q1 v061, 250 m, 16-day; MCD12Q1 v061, 500 m, yearly land cover).

The subsets are 10 km x 10 km windows on the MODIS sinusoidal grid. The sinusoidal grid is
strongly sheared at this longitude (about -75.5 deg): one pixel step north moves the pixel
about 0.94 pixel widths to the west on the ground. Distances on the ground are therefore always
computed from latitude and longitude, never from row and column numbers.

Sinusoidal projection (sphere, R = 6371007.181 m):
    x = R * lon * cos(lat),  y = R * lat      (angles in radians)
"""

import json

import numpy as np
import pandas as pd

R_EARTH = 6371007.181
TOWER_LAT, TOWER_LON = 45.4094, -75.5186

# MOD13Q1 pixel reliability: 0 good, 1 marginal, 2 snow/ice, 3 cloudy, -1 fill
GOOD_RELIABILITY = (0, 1)


# ---------------------------------------------------------------- geometry

def latlon_to_sin(lat, lon):
    phi, lam = np.deg2rad(lat), np.deg2rad(lon)
    return R_EARTH * lam * np.cos(phi), R_EARTH * phi


def sin_to_latlon(x, y):
    phi = y / R_EARTH
    return np.rad2deg(phi), np.rad2deg(x / (R_EARTH * np.cos(phi)))


def latlon_to_local(lat, lon, lat0=TOWER_LAT, lon0=TOWER_LON):
    """East and north distance [m] from (lat0, lon0); accurate to < 0.1 % within 10 km."""
    east = R_EARTH * np.cos(np.deg2rad(lat0)) * np.deg2rad(np.asarray(lon) - lon0)
    north = R_EARTH * np.deg2rad(np.asarray(lat) - lat0)
    return east, north


def local_to_latlon(east, north, lat0=TOWER_LAT, lon0=TOWER_LON):
    lat = lat0 + np.rad2deg(np.asarray(north) / R_EARTH)
    lon = lon0 + np.rad2deg(np.asarray(east) / (R_EARTH * np.cos(np.deg2rad(lat0))))
    return lat, lon


class Grid:
    """Sinusoidal raster of an ORNL subset (row 0 is the northern row)."""

    def __init__(self, meta):
        self.x0 = float(meta["xllcorner"])
        self.y0 = float(meta["yllcorner"])
        self.res = float(meta["cellsize"])
        self.nrows = int(meta["nrows"])
        self.ncols = int(meta["ncols"])

    @property
    def shape(self):
        return self.nrows, self.ncols

    def centres_sin(self):
        j, i = np.meshgrid(np.arange(self.ncols), np.arange(self.nrows))
        x = self.x0 + (j + 0.5) * self.res
        y = self.y0 + (self.nrows - i - 0.5) * self.res
        return x, y

    def corners_local(self):
        """East/north [m] of the pixel corners, shape (nrows + 1, ncols + 1), for plotting."""
        j, i = np.meshgrid(np.arange(self.ncols + 1), np.arange(self.nrows + 1))
        x = self.x0 + j * self.res
        y = self.y0 + (self.nrows - i) * self.res
        return latlon_to_local(*sin_to_latlon(x, y))

    def centres_local(self):
        """East/north ground distance [m] of every pixel centre from the tower."""
        lat, lon = sin_to_latlon(*self.centres_sin())
        return latlon_to_local(lat, lon)

    def index_of_local(self, east, north):
        """Row and column of the pixel containing ground points (east, north); -1 if outside."""
        lat, lon = local_to_latlon(east, north)
        x, y = latlon_to_sin(lat, lon)
        j = np.floor((x - self.x0) / self.res).astype(int)
        i = self.nrows - 1 - np.floor((y - self.y0) / self.res).astype(int)
        out = (i < 0) | (i >= self.nrows) | (j < 0) | (j >= self.ncols)
        return np.where(out, -1, i), np.where(out, -1, j)

    def tower_pixel(self):
        i, j = self.index_of_local(np.array([0.0]), np.array([0.0]))
        return int(i[0]), int(j[0])


# ---------------------------------------------------------------- reading

def _stack(entry):
    """ORNL subset entry {meta, subset:[{d, m, v}]} -> (dates, array[t, row, col], Grid)."""
    grid = Grid(entry["meta"])
    rows = sorted(entry["subset"], key=lambda s: s["d"])
    dates = pd.to_datetime([r["d"] for r in rows])
    if dates.has_duplicates:
        raise ValueError("duplicate dates in subset")
    arr = np.array([r["v"] for r in rows], dtype=float).reshape(len(rows), *grid.shape)
    return dates, arr, grid


def read_mod13q1(path):
    """
    Read the MOD13Q1 pack and return (dates, dict of arrays[t, row, col], Grid) with
    reflectances and indices scaled to physical units and bad pixels set to NaN.
    """
    with open(path) as f:
        pack = json.load(f)
    raw, grid, dates = {}, None, None
    for key, entry in pack.items():
        band = key.split("|")[1].replace("250m_16_days_", "")
        d, a, g = _stack(entry)
        if dates is None:
            dates, grid = d, g
        else:
            # some bands start later in the archive: align on common dates
            common = dates.intersection(d)
            keep = dates.isin(common)
            dates = dates[keep]
            raw = {k: v[keep] for k, v in raw.items()}
            a = a[d.isin(common)]
        raw[band] = a
    rel = raw.pop("pixel_reliability")
    good = np.isin(rel, GOOD_RELIABILITY)
    out = {}
    for band, a in raw.items():
        v = a * 1e-4
        v[(a <= -3000) | ~good] = np.nan                 # -3000 is the MOD13Q1 fill value
        out[band] = v
    nir, swir = out.pop("NIR_reflectance"), out.pop("MIR_reflectance")
    out["NIR"], out["SWIR2"] = nir, swir
    with np.errstate(invalid="ignore", divide="ignore"):
        out["NDMI7"] = (nir - swir) / (nir + swir)
        s = np.clip(swir, 1e-3, 1.0)
        out["STR"] = (1 - s) ** 2 / (2 * s)               # SWIR transformed reflectance
    out["reliability"] = rel
    return dates, out, grid


def read_landcover(path):
    """MCD12Q1 LC_Type1 (IGBP) -> (years, array[year, row, col], Grid)."""
    with open(path) as f:
        entry = json.load(f)
    d, a, g = _stack(entry)
    return d.year.values, a.astype(int), g


# ---------------------------------------------------------------- spatial weights

def weights_from_points(grid, east, north, w):
    """Sum point weights w (e.g. footprint x cell area) into the pixels of grid."""
    i, j = grid.index_of_local(east.ravel(), north.ravel())
    ok = i >= 0
    out = np.zeros(grid.shape)
    np.add.at(out, (i[ok], j[ok]), w.ravel()[ok])
    return out


def disc_weights(grid, radius):
    """Equal weights for all pixels whose centre lies within radius [m] of the tower."""
    e, n = grid.centres_local()
    return (np.hypot(e, n) <= radius).astype(float)


def disc_coverage(grid, radius):
    """
    Share of the pixel centres within radius [m] of the tower that the subset really holds.

    A subset that is square in row and column is a parallelogram on the ground, so it can
    miss part of a disc even if its half-width equals the radius. The reference count comes
    from the same grid, padded until it contains the whole disc.
    """
    i, j = grid.tower_pixel()
    if i < 0:
        raise ValueError("the tower lies outside the subset")
    pad = int(np.ceil(3 * radius / grid.res)) + 1
    full = Grid({"xllcorner": grid.x0 - pad * grid.res, "yllcorner": grid.y0 - pad * grid.res,
                 "cellsize": grid.res, "nrows": grid.nrows + 2 * pad, "ncols": grid.ncols + 2 * pad})
    return float(disc_weights(grid, radius).sum() / disc_weights(full, radius).sum())


def single_pixel_weights(grid):
    w = np.zeros(grid.shape)
    w[grid.tower_pixel()] = 1.0
    return w


def resample_weights(src_grid, src_w, dst_grid):
    """Move weights from one grid to another (e.g. 500 m land cover mask -> 250 m)."""
    e, n = dst_grid.centres_local()
    i, j = src_grid.index_of_local(e, n)
    out = np.where(i >= 0, src_w[np.clip(i, 0, None), np.clip(j, 0, None)], 0.0)
    return out


def weighted_series(arr, w, min_cover=0.5):
    """
    Weighted mean over pixels for every time step. Missing pixels are dropped and the
    weights renormalised; the value is NaN if the valid pixels carry less than min_cover
    of the total weight.
    """
    w = w / w.sum()
    valid = np.isfinite(arr)
    num = np.nansum(np.where(valid, arr, 0.0) * w, axis=(1, 2))
    cov = np.sum(valid * w, axis=(1, 2))
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / cov
    out[cov < min_cover] = np.nan
    return out, cov
