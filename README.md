# Which MODIS pixels represent a flux tower? Mer Bleue bog, 2000–2020

## Research question

Eddy covariance towers measure the CO<sub>2</sub> exchange of a few hectares; satellite upscaling
lets much larger pixels stand for them. Can MODIS follow the **year-to-year** carbon balance of the
Mer Bleue bog (AmeriFlux CA-Mer, Ontario), and how much does that depend on **which pixels** are
taken to represent the tower?

## Key findings

| MODIS window | r, annual NEE vs EVI (95 % interval) | r minus footprint r (95 % interval) | Leave-one-year-out RMSE |
|---|---|---|---|
| Footprint-weighted | −0.71 (−0.88, −0.45) | – | 28.4 |
| Single tower pixel | −0.71 (−0.88, −0.45) | 0.00 (−0.04, 0.05) | 28.6 |
| 1 km disc | −0.46 (−0.74, −0.11) | 0.25 (0.08, 0.47) | 36.0 |
| 3 km disc | −0.26 (−0.64, 0.23) | 0.45 (0.08, 0.88) | 40.1 |
| Long-term mean, no satellite data | – | – | 38.8 |

RMSE in gC m<sup>−2</sup> yr<sup>−1</sup>; n = 21 years; all windows are in `results/summary.json`.

1. **Year to year, the window matters.** The EVI–NEE relation is strongest at the tower and is lost
   within a few kilometres, even where the land cover class does not change.
2. **Footprint weighting is not better than the single tower pixel.** 80 % of the daytime flux comes
   from within 79 m, so one 250 m pixel already holds 69 % of the footprint.
3. **For the seasonal cycle, the window does not matter:** r = 0.72–0.73 for 16-day GPP against
   EVI × solar radiation in every window.
4. **Dry years remain uncertain.** In the seven driest summers the EVI model predicts 19 gC
   m<sup>−2</sup> yr<sup>−1</sup> too much uptake. This falls to 1 if ten years are called dry, and the
   advantage of a moisture index (NDMI7) is not significant (11, 95 % interval −4 to 27).

![Correlation with tower fluxes by spatial window](figures/fig3_scale_effect.png)

## Data

| Data | Use | Source |
|---|---|---|
| AmeriFlux FLUXNET-1F CA-Mer v1.3_r1 | daily and annual fluxes, meteorology | [10.17190/AMF/2571102](https://doi.org/10.17190/AMF/2571102) |
| AmeriFlux BASE CA-Mer v2-5 | half-hourly water table, wind and turbulence | [10.17190/AMF/2448423](https://doi.org/10.17190/AMF/2448423) |
| MOD13Q1 v061 (250 m, 16-day) | EVI, NIR and band 7 reflectance, reliability | [10.5067/MODIS/MOD13Q1.061](https://doi.org/10.5067/MODIS/MOD13Q1.061) |
| MCD12Q1 v061 (500 m, yearly) | IGBP land cover | [10.5067/MODIS/MCD12Q1.061](https://doi.org/10.5067/MODIS/MCD12Q1.061) |

## Method

1. A flux footprint (FFP model) is computed for 48,961 daytime half-hours, May–September 2004–2020,
   and averaged on a 10 m grid.
2. Each footprint cell is assigned to its MODIS pixel. Distances are always computed on the ground,
   because the sinusoidal grid is strongly sheared here: one pixel north is 0.94 pixel widths west.
3. Growing-season indices from each window are compared with annual NEE by correlation and by linear
   models that predict each year from the others.

NEE is used instead of GPP because the partitioned fluxes jump by about 270 gC m<sup>−2</sup>
yr<sup>−1</sup> between 2003 and 2004, while NEE and MODIS do not. Details are in
[`docs/methods.md`](docs/methods.md).

## Validation

- Leaving out blocks of three or seven years gives the same ranking as leaving out single years
  (footprint 28 and 29, long-term mean 40 and 41).
- The relation survives detrending (r = −0.65), rank correlation (−0.68) and removal of the two
  weakest-uptake years (−0.62).
- Unit tests cover the published footprint properties, the grid geometry and the completeness of
  every spatial window.

## Limitations

- **One site and 21 years.** The results describe Mer Bleue and are not evidence for other peatlands.
- **The 5 km window is incomplete.** The square MODIS subset is a parallelogram on the ground and
  holds only 80 % of the pixels within 5 km. The 5 km results are kept but marked; the bog mask is cut
  by the same edge. Windows up to 3 km are complete.
- The footprint covers daytime in the growing season, while annual NEE includes nights and winter.
- The cause of the 2004 step in the partitioned fluxes is not known to me.

## Reproduce

```bash
pip install -r requirements.txt
python -m pytest
python run_analysis.py                                                      # figures/ and results/
python src/preprocess.py --windows-only data/raw/modis data/processed       # optional: rebuild windows
```

These steps need no download. Rebuilding the footprint needs the AmeriFlux files (free account); see
[`docs/methods.md`](docs/methods.md#full-rebuild). Tested with Python 3.12 and 3.13.

## Origin of the components

| Component | Origin |
|---|---|
| Footprint model | published (Kljun et al. 2015), implemented here from the paper's equations |
| Moisture index STR | published (Sadeghi et al. 2017; use in peatlands: Burdun et al. 2020) |
| Flux, meteorology and MODIS data | external, listed above |
| Window comparison, year-to-year tests, code and figures | this project |

The December 2026 revision (window completeness, robustness checks, tests and documentation) was made
with the help of an AI assistant (Claude, Anthropic).

## References and licence

Full list and acknowledgements: [`docs/references.md`](docs/references.md). Code: MIT. The tables in
`data/processed/` are derived from AmeriFlux data and shared under CC BY 4.0.

Hamed Jamalzehi, Graduate Student, Geodesy and Geoinformation Science, TU Berlin
