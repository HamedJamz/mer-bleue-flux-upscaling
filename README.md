# How far can a satellite see a flux tower? Mer Bleue bog, 2000–2020

Eddy covariance towers measure the CO<sub>2</sub> exchange of a few hectares. To map peatland carbon
uptake, these measurements are combined with satellite data, and the satellite pixels have to
stand for what the tower sees. This project asks a simple question with 21 years of data from the
Mer Bleue bog near Ottawa (AmeriFlux site CA-Mer):

> Can MODIS follow the **year-to-year** carbon balance of the bog, and how much does that depend on
> **which pixels** are taken to represent the tower, especially in **dry years**?

To answer it, I computed the flux footprint of the tower for every daytime half-hour of the growing
season (FFP model, Kljun et al. 2015), placed it on the MODIS 250 m grid, and compared MODIS
vegetation and moisture indices from six different spatial windows with the tower record.

## Main results

**1. The tower sees a very small area.** The eddy covariance system is 3 m above a 25 cm canopy. In
daytime, May to September 2004–2020 (48,961 half-hours), 80 % of the measured flux comes from
within 79 m of the tower and 90 % from within 152 m (5 ha). One MODIS pixel holds 69 % of the
footprint and two pixels hold 92 % (Fig. 2a).

**2. For the seasonal cycle, the choice of pixels does not matter.** 16-day GPP follows
EVI × solar radiation with r = 0.72–0.73 in every window, from the single tower pixel to a 5 km
circle (Fig. 3a).

**3. For year-to-year changes, it matters a lot.** Growing-season EVI from the footprint pixels is
correlated with annual NEE at r = −0.71 (95 % bootstrap interval −0.88 to −0.45, n = 21 years).
The correlation weakens to −0.46 in a 1 km circle, −0.30 in a 5 km circle and −0.21 for all
bog-like pixels within 5 km (Fig. 3b). In a leave-one-year-out test, the footprint model predicts
annual NEE with an RMSE of 28 gC m<sup>−2</sup> yr<sup>−1</sup>; the 5 km model (39) is no better
than using the long-term mean (39) (Fig. 4). The result holds with linear trends removed
(r = −0.65), with rank correlation (−0.68) and without the two weakest-uptake years (−0.62).
Using each year's own footprint instead of the 2004–2020 mean changes r by 0.01.

Mixing of land cover is not the whole story: in MCD12Q1 the 1 km circle is 100 % the same class as
the tower pixel, and still loses a large part of the signal. Pixels a few hundred metres away from
the tower, inside the same peatland, do not share its year-to-year behaviour.

**4. Dry years are the weak point of greenness.** In the seven summers with the deepest water table,
the EVI model predicts on average 19 gC m<sup>−2</sup> yr<sup>−1</sup> more uptake than measured,
which is no better than the long-term mean (17). A SWIR moisture index (NDMI7, from MODIS band 7)
halves this dry-year bias to 8, but has a lower overall skill (RMSE 32). With only seven dry years
this is an indication, not a proof.

**5. Wetness and carbon have different spatial scales.** The SWIR transformed reflectance (STR)
follows the summer water table measured at the tower (r = 0.49 for the footprint pixels), and
equally well or better in larger windows (0.55–0.60, Fig. 5). Year-to-year wetness is a regional
signal, in line with the idea that water-table fluctuations in a peatland are synchronised over
several kilometres (Burdun et al. 2020); the carbon signal is local.

**6. Two notes on the data.**
- The partitioned fluxes (night-time method) jump between 2003 and 2004: GPP by +271 and
  ecosystem respiration by +268 gC m<sup>−2</sup> yr<sup>−1</sup> (Welch test p < 0.001), while
  measured NEE does not change (−3, p = 0.80) and MODIS shows no step (Fig. 1a). 2004 is also the
  first year with the Obukhov length in the half-hourly BASE files, which suggests a change in the
  measurement or processing system. I therefore use NEE, not GPP, for the year-to-year analysis.
- MCD12Q1 does not classify any pixel within 5 km as permanent wetland; the bog is mapped as
  savanna and woody savanna (IGBP classes 8 and 9). A land-cover-based peatland mask from this
  product would miss the bog.

**Tower record.** Mean annual NEE in 1999–2020 was −82 gC m<sup>−2</sup> yr<sup>−1</sup> (uptake).
Years with a deeper summer water table had less uptake (r = −0.48, p = 0.02, Fig. 1c); warm and
sunny growing seasons also had less uptake (r = 0.60 with temperature, 0.61 with radiation).

<p align="center"><img src="figures/fig3_scale_effect.png" width="95%"></p>

## What this means for upscaling

A footprint-matched pixel carries real information about how the bog's carbon balance changes from
year to year, but this information is lost quickly when coarser pixels or larger windows are used.
Gridded carbon products for peatlands at 0.5–10 km resolution may therefore reproduce the seasonal
cycle well and still miss most of the interannual variability, and in dry years greenness alone
overestimates the sink. Natural next steps: test the same approach at other peatland towers, use
higher resolution optical data (Sentinel-2, Landsat) and SAR moisture (Sentinel-1), and compare
with FLUXCOM-X.

## Figures

| | |
|---|---|
| ![](figures/fig1_tower_record.png) | **Fig. 1** Tower record: partitioned fluxes with the 2004 step, annual NEE, NEE vs summer water table. |
| ![](figures/fig2_footprint_and_windows.png) | **Fig. 2** (a) Footprint climatology on the sheared MODIS 250 m grid. (b) Land cover and the spatial windows. |
| ![](figures/fig3_scale_effect.png) | **Fig. 3** Correlation with tower fluxes for each spatial window: seasonal vs year-to-year. |
| ![](figures/fig4_annual_NEE_from_MODIS.png) | **Fig. 4** Annual NEE predicted from MODIS EVI, leave-one-year-out. |
| ![](figures/fig5_water_table_vs_STR.png) | **Fig. 5** Satellite moisture index vs measured water table. |

## Data

| Data | Use | Source |
|---|---|---|
| AmeriFlux FLUXNET-1F CA-Mer v1.3_r1 (1998–2020) | daily and annual NEE, GPP, RECO, meteorology | Humphreys & Lafleur (2025) |
| AmeriFlux BASE CA-Mer v2-5 | half-hourly water table depth, u\*, wind, σ<sub>v</sub>, Obukhov length | Humphreys & Lafleur (2024) |
| MOD13Q1 v061, 250 m, 16-day | EVI, NDVI, NIR and band 7 reflectance, pixel reliability | Didan (2021) |
| MCD12Q1 v061, 500 m, yearly | IGBP land cover | Friedl & Sulla-Menashe (2022) |

MODIS was retrieved as a 10 × 10 km subset centred on the tower (45.4094 N, 75.5186 W) through the
ORNL DAAC TESViS Global Subsets Tool.

## Methods in short

**Footprint.** FFP crosswind-integrated footprint and Gaussian crosswind spread (Kljun et al. 2015)
with the measured mean wind speed, u\*, σ<sub>v</sub>, Obukhov length and wind direction of each
half-hour. Measurement height z<sub>m</sub> = 3.0 m − 0.67 × 0.25 m = 2.83 m. The boundary-layer
height is not measured; I use 1000 m, which hardly matters here because z<sub>m</sub>/h < 0.003.
Half-hours outside the FFP limits (u\* < 0.1 m s<sup>−1</sup>, z<sub>m</sub>/L < −15.5) are
skipped. Only daytime (sun > 10° above the horizon) half-hours of May–September are used, as these
carry the CO<sub>2</sub> uptake. The footprints are averaged on a 10 m grid (±1 km).

**MODIS geometry.** At this longitude the sinusoidal grid is strongly sheared: one pixel step north
moves the pixel 0.94 pixel widths west on the ground. All distances are therefore computed from
latitude and longitude. Each 10 m footprint cell is assigned to the MODIS pixel that contains it,
which gives the footprint weight of every pixel.

**Spatial windows.** Footprint-weighted pixels; the single pixel containing the tower; all pixels
with centres within 1, 2 and 5 km; and the connected patch of IGBP classes 8/9 around the tower
within 5 km ("bog-like land cover").

**Indices.** EVI; NDMI7 = (NIR − SWIR<sub>2.1 µm</sub>)/(NIR + SWIR<sub>2.1 µm</sub>); STR =
(1 − SWIR)²/(2 SWIR) (Sadeghi et al. 2017), as used for peatland water tables by Burdun et al.
(2020). Only pixels with reliability 0 (good) or 1 (marginal) are used.

**Statistics.** 16-day tower means are matched to the 16-day composites. Growing-season (May–Sep)
means of the indices are compared with annual NEE (2000–2020). Pearson r with 95 % bootstrap
intervals (5000 resamples of years). Leave-one-year-out linear models for annual NEE. Dry years:
the 7 years (one third) with the deepest mean June–August water table.

## Limitations

- 21 years is a short sample for interannual statistics; the confidence intervals are wide.
- The footprint model assumes horizontally homogeneous turbulence; the boundary-layer height is
  assumed. With a different grid (4 m, ±2.5 km) the tower pixel share changes from 69 % to 67 %.
- The gridded footprint sum is 1.00 ± 0.01: about 2 % of the flux comes from beyond 1 km, and the
  10 m grid slightly over-represents the first metres near the tower. Both effects are small
  compared with the pixel size.
- Night-time and winter footprints are not included, while annual NEE includes them.
- MOD13Q1 composites mix days within each 16-day period, and residual cloud and snow remain.
- The 2004 step in GPP and RECO is reported, not explained; the site team will know its cause.

## How to run

```bash
pip install -r requirements.txt
python -m pytest tests                          # 14 checks of the footprint, geometry and helpers
python run_analysis.py                          # figures/, results/ from data/processed and data/raw/modis
```

To rebuild everything from the raw data:

```bash
# 1. AmeriFlux data (free account, CC-BY-4.0): download the FLUXNET and BASE files of CA-Mer from
#    https://ameriflux.lbl.gov/sites/siteinfo/CA-Mer and unzip them into data/raw/flux/
# 2. MODIS subsets (about 1 h)
python src/download_modis.py data/raw/modis
# 3. processing (about 2 min) and analysis
python src/preprocess.py data/raw/flux data/raw/modis data/processed
python run_analysis.py
```

## Repository structure

```
src/footprint.py       FFP footprint model (Kljun et al. 2015) and climatology
src/modis.py           MODIS sinusoidal geometry, reading, QA, spatial weights
src/flux.py            reading AmeriFlux FLUXNET and BASE files, annual and 16-day tables
src/preprocess.py      step 1: processed tables, footprint climatology, spatial windows
src/download_modis.py  MODIS download from the ORNL DAAC API
src/plots.py           figures
run_analysis.py        step 2: statistics, models, figures, results/summary.json
tests/test_core.py     unit tests
data/processed/        tables derived from the AmeriFlux data, footprint climatology
data/raw/modis/        MODIS subsets used here
results/               summary.json, annual and 16-day tables, predictions
```

## References

- Burdun, I., Bechtold, M., Sagris, V., Lohila, A., Humphreys, E., Desai, A. R., Nilsson, M. B., De Lannoy, G., Mander, Ü. (2020). Satellite determination of peatland water table temporal dynamics by localizing representative pixels of a SWIR-based moisture index. *Remote Sensing* 12, 2936. https://doi.org/10.3390/rs12182936
- Chu, H., Luo, X., et al. (2021). Representativeness of eddy-covariance flux footprints for areas surrounding AmeriFlux sites. *Agricultural and Forest Meteorology* 301–302, 108350. https://doi.org/10.1016/j.agrformet.2021.108350
- Didan, K. (2021). MODIS/Terra Vegetation Indices 16-Day L3 Global 250m SIN Grid V061. NASA LP DAAC. https://doi.org/10.5067/MODIS/MOD13Q1.061
- Friedl, M., Sulla-Menashe, D. (2022). MODIS/Terra+Aqua Land Cover Type Yearly L3 Global 500m SIN Grid V061. NASA LP DAAC. https://doi.org/10.5067/MODIS/MCD12Q1.061
- Huete, A., Didan, K., Miura, T., Rodriguez, E., Gao, X., Ferreira, L. (2002). Overview of the radiometric and biophysical performance of the MODIS vegetation indices. *Remote Sensing of Environment* 83, 195–213. https://doi.org/10.1016/S0034-4257(02)00096-2
- Humphreys, E. R., Charron, C., Brown, M., Jones, R. (2014). Two bogs in the Canadian Hudson Bay Lowlands and a temperate bog reveal similar annual net ecosystem exchange of CO<sub>2</sub>. *Arctic, Antarctic, and Alpine Research* 46, 103–113. https://doi.org/10.1657/1938-4246.46.1.103
- Kljun, N., Calanca, P., Rotach, M. W., Schmid, H. P. (2015). A simple two-dimensional parameterisation for Flux Footprint Prediction (FFP). *Geoscientific Model Development* 8, 3695–3713. https://doi.org/10.5194/gmd-8-3695-2015
- Lafleur, P. M., Roulet, N. T., Bubier, J. L., Frolking, S., Moore, T. R. (2003). Interannual variability in the peatland-atmosphere carbon dioxide exchange at an ombrotrophic bog. *Global Biogeochemical Cycles* 17(2). https://doi.org/10.1029/2002GB001983
- ORNL DAAC (2017). Terrestrial Ecology Subsetting & Visualization Services (TESViS) Global Subsets Tool. https://doi.org/10.3334/ORNLDAAC/1379
- Pastorello, G., Trotta, C., Canfora, E., et al. (2020). The FLUXNET2015 dataset and the ONEFlux processing pipeline for eddy covariance data. *Scientific Data* 7, 225. https://doi.org/10.1038/s41597-020-0534-3
- Reichstein, M., Falge, E., et al. (2005). On the separation of net ecosystem exchange into assimilation and ecosystem respiration. *Global Change Biology* 11, 1424–1439. https://doi.org/10.1111/j.1365-2486.2005.001002.x
- Roulet, N. T., Lafleur, P. M., Richard, P. J. H., Moore, T. R., Humphreys, E. R., Bubier, J. (2007). Contemporary carbon balance and late Holocene carbon accumulation in a northern peatland. *Global Change Biology* 13, 397–411. https://doi.org/10.1111/j.1365-2486.2006.01292.x
- Sadeghi, M., Babaeian, E., Tuller, M., Jones, S. B. (2017). The optical trapezoid model: A novel approach to remote sensing of soil moisture applied to Sentinel-2 and Landsat-8 observations. *Remote Sensing of Environment* 198, 52–68. https://doi.org/10.1016/j.rse.2017.05.041

### Data citations

- Humphreys, E., Lafleur, P. (2025). AmeriFlux FLUXNET-1F CA-Mer Ontario - Eastern Peatland, Mer Bleue, Ver. v1.3_r1 (1998-2020). AmeriFlux AMP (Dataset). https://doi.org/10.17190/AMF/2571102
- Humphreys, E., Lafleur, P. (2024). AmeriFlux BASE CA-Mer Ontario - Eastern Peatland, Mer Bleue, Ver. 2-5. AmeriFlux AMP (Dataset). https://doi.org/10.17190/AMF/2448423

### Acknowledgements

I thank Elyn Humphreys and Peter Lafleur and everyone who has kept the Mer Bleue tower running for
more than two decades. FLUXNET data products were produced and harmonized by eddy covariance
regional networks and data processing centers, including AmeriFlux, ChinaFlux, European Fluxes
Database, ICOS, JapanFlux, KoFlux, OzFlux, SAEON, and TERN. These products also include a modified
version of ERA5 hourly data provided by the Copernicus Climate Change Service. Funding for the
AmeriFlux data service was provided by the U.S. Department of Energy Office of Science.

### Data availability

The FLUXNET data products used in this work were downloaded from the AmeriFlux data portal
(https://ameriflux.lbl.gov) on 3 December 2026. The AmeriFlux BASE data were downloaded from the
same portal on the same day. The MODIS subsets were retrieved from the ORNL DAAC TESViS Global
Subsets Tool (https://modis.ornl.gov) on 3 December 2026. The AmeriFlux data are licensed under
CC-BY-4.0; the derived tables in `data/processed/` are shared under the same licence.

## Author

Hamed Jamalzehi · [github.com/HamedJamz](https://github.com/HamedJamz)

Code: MIT licence (see `LICENSE`). Data: see the licences of the data sources above.
