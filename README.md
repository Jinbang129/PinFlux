# PinFlux

**Eight-day terrestrial gross primary productivity from VIIRS at a nominal resolution of 500 m**

Jinbang Peng and Jingfeng Xiao · [Global Ecology Group, University of New Hampshire](https://globalecology.unh.edu/)

[Open PinFlux Explorer](https://globalecology-486921.projects.earthengine.app/view/globalecology) · [Code and data guide (PDF)](PinFlux_Code_and_Data_Guide.pdf) · [Reproduce the analysis](README_PIN.md)

PinFlux estimates how much carbon terrestrial vegetation takes up through photosynthesis. Each map reports the mean daily rate over one composite interval. Intervals start on 1 January and repeat every eight days. The final interval of the year contains five or six days.

## Explore the maps

Open **[PinFlux Explorer](https://globalecology-486921.projects.earthengine.app/view/globalecology)** in a browser to inspect GPP, calibrated uncertainty and environmental inputs. Choose a year and a period, then click a pixel with the Data Inspector. The EC Site Inspector pairs mapped estimates with available tower observations. The drought and heatwave inventory covers 58 evaluation sites.

## Read PinFlux in Earth Engine

1. Copy [PinFlux.js](PinFlux.js) into the [Earth Engine Code Editor](https://code.earthengine.google.com/) under your own [Earth Engine project](https://developers.google.com/earth-engine/guides/access).
2. Select **Run** to map the latest available interval. The Console lists all available start dates. To select another date, set `START_DATE` to an entry such as `'2019-07-04'`.
3. Use the `pinFlux` image collection in the same script for regional or time-series analysis. The example below samples an eight-day interval at a point.

```javascript
var july = ee.Image(pinFlux.filterDate('2019-07-04', '2019-07-05').first());
print('Mean daily GPP and uncertainty', july.reduceRegion({
  reducer: ee.Reducer.first(),
  geometry: ee.Geometry.Point([-85.078125, 37.899]),
  scale: 463.3127165
}));
```

The script reads shared data and creates no export tasks. [PinFlux_Explorer.js](PinFlux_Explorer.js) provides the interactive application for the Code Editor.

## Reading the maps

| Band returned by PinFlux.js | Interpretation |
| --- | --- |
| `GPP` | Mean daily GPP in g C m⁻² d⁻¹ |
| `Uncertainty_Calibrated` | Calibrated ensemble spread in g C m⁻² d⁻¹ |
| `QC_FLAGS` | Eight quality and availability flags stored in one byte |

The script combines [the archive](https://code.earthengine.google.com/?asset=projects/globalecology-486921/assets/GPP_full_land_coverage) and [subsequent maps](https://code.earthengine.google.com/?asset=projects/globalecology-486921/assets/PIN_GPP) by UTC start date. An updated map takes precedence when both sources cover the same interval. Each output image records its source in `source_asset`. Consult the list of available dates for actual coverage.

Raw collections use different quality-bit positions. The script aligns them and scales the two continuous bands by 0.001. **Values returned by PinFlux.js are already in physical units.** Each band retains its own mask.

| Bit in PinFlux.js | Meaning when set | Bit in raw archive | Bit in raw PIN_GPP |
| --- | --- | --- | --- |
| 0 | Direct VIIRS reflectance | 0 | 0 |
| 1 | Direct daytime and nighttime surface temperature | 1 | 1 |
| 2 | Soil input passed its quality criterion | 7 | 2 |
| 3 | Meteorological input passed its quality criterion | 6 | 3 |
| 4 | Illumination criterion met | 3 | 4 |
| 5 | Land | 4 | 5 |
| 6 | Main configuration | 2 | 6 |
| 7 | Model estimate available | 5 | 7 |

A model estimate of zero has bit 7 set. A zero assigned by the mapping rules has bit 7 clear. To retain only model estimates, use `july.updateMask(july.select('QC_FLAGS').bitwiseAnd(128).neq(0))`. Missing uncertainty does not imply zero spread.

For monthly carbon uptake, multiply each rate by the number of days its interval overlaps the month. Sum contributions in g C m⁻² and report the number of days covered at each pixel. Use `period_start`, `period_end_exclusive` and `period_days` to handle month and year boundaries.

## Model and observations

The physiologically informed network (Pin module) generates features representing light, efficiency and their product. The estimation head combines random forest, gradient-boosted decision trees and support vector regression. The Main configuration includes vegetation class indicators. Fallback omits those indicators from both components. Tower classes define the site analyses and annual MCD12Q1 classes determine the mapping configuration.

[PinFlux_Step1_8.js](PinFlux_Step1_8.js) implements the study workflow. [README_PIN.md](README_PIN.md) describes the input tables, site partitions, [local fitting](fit_pin.py), evaluation and global mapping. The original data providers' terms apply to the use and redistribution of tower observations.
