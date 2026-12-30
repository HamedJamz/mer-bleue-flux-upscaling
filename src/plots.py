"""Figures for run_analysis.py."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                       # noqa: E402
from matplotlib.colors import ListedColormap, BoundaryNorm  # noqa: E402
from matplotlib.patches import Patch, Circle          # noqa: E402

import footprint as fp                                # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
GREY, LIGHT, INK, INK2 = "#9a9a9a", "#d9d9d9", "#191919", "#666666"

# IGBP classes of MCD12Q1 LC_Type1, grouped for the map
LC_GROUPS = {
    "bog (IGBP savanna / woody savanna)": [8, 9],
    "cropland and cropland mosaic": [12, 14],
    "forest, grassland, water, other": [1, 2, 3, 4, 5, 6, 7, 10, 11, 15, 16, 17],
    "urban": [13],
}
LC_COLOURS = [AQUA, ORANGE, BLUE, GREY]

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
    "savefig.dpi": 200, "savefig.bbox": "tight", "figure.facecolor": "white",
})


def window_label(name, coverage):
    """Window name, with the covered share if the MODIS subset cuts the window."""
    c = coverage.get(name, 1.0)
    return name if c > 0.999 else f"{name} ({c:.0%} covered)"


def _label(ax, s):
    ax.set_title(f"({s}) " + ax.get_title())


def fig_tower_record(a, step_year, summary, path):
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.4), gridspec_kw={"width_ratios": [1.3, 1.3, 1]})
    yrs = a.index.values

    ax = axs[0]
    ax.axvspan(yrs[0] - 0.5, step_year - 0.5, color=LIGHT, alpha=0.5, lw=0)
    ax.plot(yrs, a["GPP"], "-o", color=BLUE, ms=4, lw=1.6, label="GPP")
    ax.plot(yrs, a["RECO"], "-s", color=ORANGE, ms=4, lw=1.6, label="ecosystem respiration")
    st = summary["step_2004"]
    ax.text(yrs[0] + 0.1, 880, f"1999-2003\nGPP {st['GPP']['mean_1999_2003']:.0f}", fontsize=7.5, color=INK2, va="top")
    ax.text(step_year + 0.3, 880, f"2004-2020: GPP {st['GPP']['mean_2004_2020']:.0f}", fontsize=7.5, color=INK2, va="top")
    ax.set_ylim(200, 900)
    ax.set_ylabel("gC m$^{-2}$ yr$^{-1}$")
    ax.set_title("Partitioned fluxes (night-time method)")
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    _label(ax, "a")

    ax = axs[1]
    dry = set(summary["dry_years"])
    cols = [ORANGE if y in dry else BLUE for y in yrs]
    ax.bar(yrs, a["NEE"], color=cols, width=0.75)
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_ylabel("NEE (gC m$^{-2}$ yr$^{-1}$)")
    ax.set_title("Annual net ecosystem exchange (negative = uptake)")
    ax.legend(handles=[Patch(color=ORANGE, label="7 driest summers 2000-2020"),
                       Patch(color=BLUE, label="other years")], frameon=False, loc="lower center", fontsize=8, ncol=2)
    ax.set_ylim(-175, 5)
    _label(ax, "b")

    ax = axs[2]
    m = a["WTD_jja"].notna()
    ax.scatter(a["WTD_jja"][m] * 100, a["NEE"][m], s=28, color=[c for c, k in zip(cols, m) if k],
               edgecolor="white", linewidth=0.8, zorder=3)
    b = np.polyfit(a["WTD_jja"][m] * 100, a["NEE"][m], 1)
    xx = np.array([a["WTD_jja"].min(), a["WTD_jja"].max()]) * 100
    ax.plot(xx, np.polyval(b, xx), color=INK2, lw=1)
    d = summary["annual_NEE_drivers_1999_2020"]["WTD_jja"]
    ax.text(0.97, 0.95, f"r = {d['r_with_annual_NEE']:.2f}, p = {d['p']:.3f}\nn = {d['n']} years",
            transform=ax.transAxes, ha="right", va="top", fontsize=8)
    ax.set_xlabel("mean water table June-August (cm, below surface < 0)")
    ax.set_ylabel("annual NEE (gC m$^{-2}$ yr$^{-1}$)")
    ax.set_title("Wetter summer, more uptake")
    _label(ax, "c")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_footprint(fpz, gz, grid, lc_grid, weights, summary, path):
    fig, axs = plt.subplots(1, 2, figsize=(11, 5.2))
    ce, cn = grid.corners_local()

    # a: footprint and the 250 m pixels
    ax = axs[0]
    w = weights["footprint"] / weights["footprint"].sum()
    pm = ax.pcolormesh(ce, cn, np.ma.masked_less(w, 1e-3), cmap="Blues", vmin=0, vmax=0.75,
                       edgecolors="#bbbbbb", linewidth=0.4)
    ax.pcolormesh(ce, cn, np.zeros_like(w), facecolor="none", edgecolors="#cccccc", linewidth=0.4)
    f, e, n = fpz["f_all"], fpz["east"], fpz["north"]
    levels = [fp.source_area_level(f, q) for q in (0.9, 0.8, 0.5)]
    cs = ax.contour(e, n, f, levels=levels, colors=[ORANGE], linewidths=[0.8, 1.2, 1.8])
    ax.clabel(cs, fmt={levels[0]: "90 %", levels[1]: "80 %", levels[2]: "50 %"}, fontsize=7)
    ax.plot(0, 0, marker="^", color=INK, ms=7)
    for i in range(w.shape[0]):
        for j in range(w.shape[1]):
            if w[i, j] > 0.03:
                ec = ce[i:i + 2, j:j + 2].mean()
                nc = cn[i:i + 2, j:j + 2].mean()
                ax.text(ec, nc, f"{w[i, j]:.0%}", ha="center", va="center", fontsize=8,
                        color="white" if w[i, j] > 0.4 else INK)
    lim = 550
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("east of tower (m)")
    ax.set_ylabel("north of tower (m)")
    fs = summary["footprint"]
    ax.set_title(f"Daytime footprint, May-Sep 2004-2020 (FFP)\n80 % of the flux from within "
                 f"{fs['source_area_80_max_distance_m']:.0f} m; grey = MODIS 250 m pixels")
    cb = fig.colorbar(pm, ax=ax, shrink=0.7, pad=0.02)
    cb.set_label("share of footprint per pixel")
    _label(ax, "a")

    # b: land cover and the spatial windows
    ax = axs[1]
    lce, lcn = lc_grid.corners_local()
    lc = gz["lc_mode"]
    grp = np.full(lc.shape, np.nan)
    for g, cls in enumerate(LC_GROUPS.values()):
        grp[np.isin(lc, cls)] = g
    cmap = ListedColormap(LC_COLOURS)
    ax.pcolormesh(lce, lcn, grp, cmap=cmap, norm=BoundaryNorm(np.arange(-0.5, 4), 4), alpha=0.55, linewidth=0, edgecolors="face", antialiased=True)
    e250, n250 = gz["east"], gz["north"]
    bog = weights["bog-like land cover"] > 0
    ax.contour(e250, n250, bog.astype(float), levels=[0.5], colors=[INK], linewidths=1.0, linestyles="--")
    for r in (1000, 2000, 3000, 5000):
        ax.add_patch(Circle((0, 0), r, fill=False, color=INK, lw=1.0))
        ax.text(r * 0.72, r * 0.72, f"{r // 1000} km", fontsize=8, color=INK)
    ax.plot(0, 0, marker="^", color=INK, ms=7)
    ax.set_xlim(-5600, 5600)
    ax.set_ylim(-5600, 5600)
    ax.set_aspect("equal")
    ax.set_xlabel("east of tower (m)")
    ax.set_ylabel("north of tower (m)")
    ax.set_title("MCD12Q1 land cover (most frequent class 2001-2020)\nand the windows compared; dashed = bog-like mask; white = outside the subset")
    handles = [Patch(color=c, alpha=0.55, label=g) for g, c in zip(LC_GROUPS, LC_COLOURS)]
    ax.legend(handles=handles, frameon=True, framealpha=0.9, fontsize=7.5, loc="lower left")
    _label(ax, "b")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_scale(scale, names, coverage, path):
    keys = list(names)
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.4), sharey=True)
    specs = [("r_16day_GPP_vs_EVIxSW", None, "16-day GPP vs EVI x solar radiation\n(seasonal cycle, May-Sep)"),
             ("r_annual_NEE_vs_EVI", "ci_annual_NEE_vs_EVI", "Annual NEE vs growing-season EVI\n(year-to-year, 2000-2020)"),
             ("r_annual_NEE_vs_NDMI7", "ci_annual_NEE_vs_NDMI7", "Annual NEE vs growing-season NDMI7\n(year-to-year, 2000-2020)")]
    ypos = np.arange(len(keys))[::-1]
    for ax, (key, ci, title), lab in zip(axs, specs, "abc"):
        vals = np.array([scale[k][key] for k in keys])
        cols = [BLUE if k in ("footprint", "tower pixel") else GREY for k in keys]
        ax.barh(ypos, vals, color=cols, height=0.6)
        if ci:
            lo = np.array([scale[k][ci][0] for k in keys])
            hi = np.array([scale[k][ci][1] for k in keys])
            ax.errorbar(vals, ypos, xerr=[vals - lo, hi - vals], fmt="none", ecolor=INK, elinewidth=0.8, capsize=2)
        for y, v in zip(ypos, vals):
            ax.text(v + (0.03 if v >= 0 else -0.03), y + 0.3, f"{v:.2f}", va="center",
                    ha="left" if v >= 0 else "right", fontsize=8, color=INK)
        ax.axvline(0, color=INK2, lw=0.8)
        ax.set_xlim(-1, 1)
        ax.set_xticks([-1, -0.5, 0, 0.5, 1])
        ax.set_title(title)
        ax.set_xlabel("Pearson r")
        _label(ax, lab)
    axs[0].set_yticks(ypos)
    axs[0].set_yticklabels([window_label(k, coverage) for k in keys])
    fig.text(0.99, -0.02, "Bars in b and c: 95 % bootstrap intervals (years resampled). "
             "Negative r: higher index, more CO$_2$ uptake.", ha="right", fontsize=7.5, color=INK2)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_loyo(table, summary, path):
    fig, ax = plt.subplots(figsize=(8.5, 3.6))
    yrs = table.index.values
    for y in yrs[table["dry"].values.astype(bool)]:
        ax.axvspan(y - 0.5, y + 0.5, color=LIGHT, alpha=0.6, lw=0)
    ax.plot(yrs, table["NEE_obs"], "-o", color=INK, ms=4, lw=1.6, label="tower (observed)")
    m = summary["loyo_annual_NEE"]
    for key, c, mk in (("EVI | footprint", BLUE, "s"), ("EVI | 3 km", ORANGE, "D")):
        ax.plot(yrs, table[f"pred {key}"], "-" + mk, color=c, ms=3.5, lw=1.2,
                label=f"MODIS, {key.split('| ')[1]} (RMSE {m[key]['rmse']:.0f}, r = {m[key]['r']:.2f})")
    ax.set_ylabel("annual NEE (gC m$^{-2}$ yr$^{-1}$)")
    ax.set_title("Annual NEE predicted from growing-season MODIS EVI, leave-one-year-out (grey: 7 driest summers)")
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3)
    ax.set_xticks(yrs[::2])
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_water_table(ann, yr, gs, summary, path):
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.6), gridspec_kw={"width_ratios": [1, 1.6]})
    ax = axs[0]
    x, y = yr["STR|footprint"], ann["WTD_jja"] * 100
    dry = ann.index.isin(summary["dry_years"])
    ax.scatter(x, y, s=28, color=[ORANGE if d else BLUE for d in dry], edgecolor="white", linewidth=0.8, zorder=3)
    b = np.polyfit(x, y, 1)
    xx = np.array([x.min(), x.max()])
    ax.plot(xx, np.polyval(b, xx), color=INK2, lw=1)
    s = summary["scale"]["footprint"]
    ax.text(0.03, 0.95, f"r = {s['r_annual_WTD_vs_STR']:.2f} "
            f"[{s['ci_annual_WTD_vs_STR'][0]:.2f}, {s['ci_annual_WTD_vs_STR'][1]:.2f}]",
            transform=ax.transAxes, va="top", fontsize=8)
    ax.set_xlabel("growing-season STR, footprint pixels")
    ax.set_ylabel("water table June-August (cm)")
    ax.set_title("SWIR moisture index vs water table")
    _label(ax, "a")

    ax = axs[1]
    z = lambda v: (v - v.mean()) / v.std()          # noqa: E731
    yrs = ann.index.values
    ax.axhline(0, color=INK2, lw=0.8)
    ax.plot(yrs, z(ann["WTD_jja"]), "-o", color=INK, ms=4, lw=1.5, label="water table, June-August (tower)")
    ax.plot(yrs, z(yr["STR|footprint"]), "-s", color=BLUE, ms=3.5, lw=1.2, label="STR, footprint pixels")
    ax.plot(yrs, z(yr["STR|3 km"]), "-D", color=ORANGE, ms=3, lw=1.0, label="STR, 3 km window")
    ax.set_ylabel("standardised anomaly")
    ax.set_title("Year-to-year wetness, tower and satellite")
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3)
    ax.set_xticks(yrs[::2])
    _label(ax, "b")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
