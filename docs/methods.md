# Methods and additional results

## Footprint

FFP crosswind-integrated footprint and Gaussian crosswind spread (Kljun et al. 2015), driven by the
measured mean wind speed, u\*, σ<sub>v</sub>, Obukhov length and wind direction of each half-hour.

- Measurement height z<sub>m</sub> = 3.0 m − 0.67 × 0.25 m = 2.83 m.
- The boundary-layer height is not measured. I use 1000 m; z<sub>m</sub>/h < 0.003, so it hardly matters.
- Half-hours outside the FFP limits (u\* < 0.1 m s<sup>−1</sup>, z<sub>m</sub>/L < −15.5) are skipped.
- Only daytime half-hours (sun > 10° above the horizon) of May–September are used.
- 80 % of the flux comes from within 79 m and 90 % from within 152 m (5 ha). The tower pixel holds 69 %
  of the footprint and the two largest pixels 92 %.
- With a 4 m grid of ±2.5 km the tower pixel share changes from 69 % to 67 %. The gridded sum is
  1.00 ± 0.01: about 2 % of the flux comes from beyond 1 km, and the 10 m grid slightly
  over-represents the first metres.

![Footprint and windows](../figures/fig2_footprint_and_windows.png)

## MODIS geometry and window completeness

In the sinusoidal projection x = R λ cos φ. West of Greenwich, moving north at constant x therefore
moves a pixel west: by |λ| sin φ = 0.94 pixel widths per row at this site. A subset that is square in
rows and columns is a parallelogram on the ground.

The subset has 41 × 41 pixels (±5 km in rows and columns). `modis.disc_coverage` compares the pixels
within a radius with those of an unlimited grid:

| Radius | Pixels present | Pixels expected | Covered |
|---|---|---|---|
| 1 km | 58 | 58 | 100 % |
| 2 km | 236 | 236 | 100 % |
| 3 km | 527 | 527 | 100 % |
| 5 km | 1165 | 1464 | 79.6 % |

The missing part lies in the north-east and south-west. The 5 km results are kept for comparison; the
3 km window was added as the largest complete whole-kilometre disc. A complete 5 km disc needs a
subset of ±7 km.

## Windows and indices

Windows: footprint-weighted pixels; the pixel containing the tower; pixels with centres within 1, 2, 3
and 5 km; and the connected patch of IGBP classes 8 and 9 around the tower, cut at 5 km ("bog-like land
cover"). MCD12Q1 has no permanent-wetland pixel within 5 km: it maps the bog as savanna and woody
savanna, so a peatland mask based on its wetland class would miss the site.

Indices: EVI; NDMI7 = (NIR − SWIR)/(NIR + SWIR) and STR = (1 − SWIR)²/(2 SWIR), with MODIS band 7
(2.1 µm). Pixels with reliability 0 (good) or 1 (marginal) are used.

## Statistics

- 16-day tower means are matched to the MODIS composites. May–September index means are compared with
  annual NEE (2000–2020).
- Intervals of r: 5000 bootstrap samples of years. Differences between two windows use the same
  resampled years for both, because the windows share the same NEE record.
- Models: linear regression, each year predicted from the other years (leave-one-year-out), repeated
  with blocks of three and seven years to test the effect of serial correlation.
- Dry years: the seven years (one third) with the deepest June–August water table.

### Sensitivity to the definition of dry years

Mean error of the predicted NEE in gC m<sup>−2</sup> yr<sup>−1</sup>; negative means too much uptake.

| Number of dry years | Long-term mean | EVI | NDMI7 |
|---|---|---|---|
| 5 | −15 | −22 | −2 |
| 6 | −17 | −20 | −7 |
| 7 (used) | −17 | −19 | −8 |
| 8 | −16 | −13 | −6 |
| 9 | −9 | −5 | 1 |
| 10 | −9 | −1 | 4 |

The errors of 2012 and 2016 (−45 and −49) drive the EVI bias.

![Annual NEE predicted from EVI](../figures/fig4_annual_NEE_from_MODIS.png)

## Additional results

**Tower record.** Mean annual NEE in 1999–2020 was −82 gC m<sup>−2</sup> yr<sup>−1</sup>. Years with a
deeper summer water table had less uptake (r = −0.48), and so had warm (0.60) and sunny (0.61) growing
seasons. These drivers are correlated with each other, so the correlations do not separate their effects.

**Step in 2004.** GPP and ecosystem respiration rise by 271 and 268 gC m<sup>−2</sup> yr<sup>−1</sup>
(2004–2020 minus 1999–2003), while NEE changes by −3. 2004 is also the first year with the Obukhov length
in the BASE file, which would fit a change in instruments or processing. This is a guess, not a finding.

![Tower record](../figures/fig1_tower_record.png)

**Water table.** STR follows the summer water table with r = 0.49 for the footprint pixels and
0.54–0.60 in larger windows. The intervals overlap widely, so the data do not show that the larger
windows are better.

![Water table and STR](../figures/fig5_water_table_vs_STR.png)

## Full rebuild

1. Download the FLUXNET and BASE files of CA-Mer from
   <https://ameriflux.lbl.gov/sites/siteinfo/CA-Mer> and unzip them into `data/raw/flux/`.
2. `python src/download_modis.py data/raw/modis` (about 1 h; replaces the included subsets)
3. `python src/preprocess.py data/raw/flux data/raw/modis data/processed` (about 2 min)
4. `python run_analysis.py`

Steps 1–3 were not repeated in the December 2026 revision. Rebuilding the windows from the included
files reproduced the stored weights exactly.
