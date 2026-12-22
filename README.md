# PinFlux

**Eight-day terrestrial gross primary productivity from VIIRS at a nominal resolution of 500 m**

Jinbang Peng and Jingfeng Xiao · [Global Ecology Group, University of New Hampshire](https://globalecology.unh.edu/)

**[Open PinFlux Explorer](https://globalecology-486921.projects.earthengine.app/view/globalecology)** · [Read the maps in Earth Engine](#read-pinflux-in-earth-engine) · [Reproduce the analysis](#reproduce-the-analysis) · [Code and data guide (PDF)](PinFlux_Code_and_Data_Guide.pdf)

PinFlux estimates how much carbon terrestrial vegetation takes up through photosynthesis. Each map reports the mean daily rate over one composite interval. Intervals start on 1 January and repeat every eight days. The final interval of the year contains five or six days.

## Explore the maps

[PinFlux Explorer](https://globalecology-486921.projects.earthengine.app/view/globalecology) runs in your browser without an Earth Engine account. Choose a layer, year and eight-day period, then use the following controls.

- **Data Inspector** shows GPP, calibrated uncertainty and environmental inputs at a point on the map.
- **EC Site Inspector** compares mapped estimates with available tower observations. The drought and heatwave inventory covers 58 evaluation sites.
- **Export map** lets you draw a rectangle and download the selected layer as a GeoTIFF.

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

The script reads shared data and creates no export tasks.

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

## Reproduce the analysis

Use [PinFlux_Step1_8.js](PinFlux_Step1_8.js) in the Earth Engine Code Editor for the eight steps below. Python fits the Pin module locally. Earth Engine uses the fitted parameters to compute the features, train the estimation head and generate evaluation tables and maps.

The physiologically informed network (Pin module) generates features representing light, efficiency and their product. The estimation head combines random forest, gradient-boosted decision trees and support vector regression. The Main configuration includes vegetation class indicators. Fallback omits those indicators from both components. Tower classes define the site analyses and annual MCD12Q1 classes determine the mapping configuration.

The original data providers' terms apply to the use and redistribution of tower observations.

### Earth Engine data sources

The table gives asset paths relative to `projects/globalecology-486921/assets/`.

| Source | Asset |
| --- | --- |
| Site inventory | `PinFlux_EC_sites_summary_261215` |
| Eight-day tower GPP for the Explorer | `PinFlux_EC_GPP_8day_chart_261215` |
| Droughts and heatwaves | `PinFlux_Explorer_events_261215` |
| Record identifiers and seeded partition | `all_sites_8day_outputs_gpp_8day_for_gee_v2_260918_8/Step3_siteIGBP_delta_precip8_fresh_siteid` |
| Mapping soil properties and source flags | `GPP_inputs_static/soilgrids_30cm_S4_1km_r10_i5_depth` |
| Tower soil properties and source flags | `GPP_inputs_static/soilgrids_mean_30cm_staged_v9_axis_gpp_sites_v2` |
| Surface temperature coefficients and climatology | `all_sites_8day_outputs/LstTskinFit_AllYears` and `meteologic_images` |

### Steps 1–3 · Observations and predictors

Set `CURRENT_STEP` to the desired number. The first two steps report annual counts from the source inventories. Step 1 summarizes 186,758 tower records and displays observations from the screened Explorer series. Step 2 summarizes 138,231 matched observations and shows example predictor records. These inventories precede the quality and site filters.

Steps 3–8 require the study input tables. Set `INPUT_FOLDER` to an authorized folder containing `Main` and `Fallback`. These inputs contain site-level observations subject to the terms of their original archives. The tables are separate from the map and Explorer datasets.

Main contains the matched predictors with one-month precipitation, site classes, quality flags, site partitions, `row_key` and `_source_feature_id`. Fallback retains the reserved observations, their locations and the original `record_id` used to identify each row. Step 3 applies the site-reported class, the 0.90 quality threshold and direct-observation criteria.

For an independent run, create an empty folder and an image collection in your own project. Set `WORK_FOLDER` and `IMAGE_COLLECTION` to their full asset paths without a trailing slash. Use a separate folder for each model fit. Earth Engine lists export tasks under **Tasks**. Start the tasks for the selected step, wait for completion, then run the same step again to use the saved outputs. A step can generate multiple sets of dependent tasks.

Step 3 writes the reserved Fallback samples to the working folder and creates a Google Drive export for `Tower0920_261216_Step3_Main.csv` in `GPP_steps`. Keep the identifiers as strings. Run Step 5 before Steps 7 and 8 to obtain the uncertainty factors.

### Local fitting · Pin module

Save the Step 3 CSV beside [fit_pin.py](fit_pin.py), [pin_fit.py](pin_fit.py) and [pin11.py](pin11.py). Run the following commands in that directory.

```sh
python -m pip install numpy pandas torch
python fit_pin.py --purpose all --fit
```

For a single fitting population, replace `all` with the corresponding name below. The option `--baseline PATH` specifies a different location for the CSV. Running without `--fit` returns the record and site counts.

| Step | Fitting population | Records used for fitting | Evaluation data |
| --- | --- | --- | --- |
| 4 | `record_split` | 84,859 records from the seeded record partition | 21,149 remaining records |
| 5 | `development` | Group 0, 81,417 records at 441 sites | Group 2, 12,400 records at 58 sites |
| 6 | `temporal_2013` through `temporal_2025` | Records before 1 January of the selected year | Records from that date through 2025 |
| 7 | `independent_test` | Groups 0 and 2, 93,817 records at 499 sites | Group 1, 12,191 records at 58 independent sites |
| 8 | `production` | All Main groups, 106,008 records at 557 sites | Global mapping |

Each population has separate Main and Fallback networks. Five site-based folds assess the Pin module within the fitting population. For each final network, an internal subset of sites determines the stopping epoch and learning-rate sequence. The network is initialized again and fitted on the full population with normalization statistics recomputed for that population.

The local output directory `local_pin/` contains one `final/Pin11_parameters_<purpose>.csv` per fitting population. Each CSV has two rows and three string columns, `fit_purpose`, `route` and `spec_json`. Import it as a nonspatial Earth Engine table with the asset name `Pin11_parameters_<purpose>` inside a folder in your own project. Set `PARAMETER_FOLDER` to that folder. For example, the production table ends in `Pin11_parameters_production`. Earth Engine uses the network weights, biases, scaling parameters and parameter bounds to compute the features for each observation and pixel.

### Steps 4–7 · Evaluation and uncertainty

**Step 4** measures performance on held-out records. The seeded draw uses the archived record identifiers. Observations from the same site can occur in both subsets.

**Step 5** compares random forest, gradient-boosted decision trees, support vector regression and a regression tree. The first three form the ensemble. For each configuration, an internal 80/20 record split estimates the ensemble weights. The three learners are then refitted on the full training population. Their hyperparameters remain fixed across the subsequent analyses.

The table ending in `S5_alpha` contains the factors that convert ensemble spread to calibrated uncertainty. Main uses one factor per tower class. Fallback uses one pooled factor from 115 records at one reserved site. Another three sites provide 504 independent Fallback observations. These four sites are excluded from fitting both configurations.

**Step 6** evaluates transfer to later years. Set `TEMPORAL_SPLIT_YEAR` to each year from 2013 through 2025 and use the corresponding local network parameters.

**Step 7** evaluates transfer to independent sites. MOD17A2HGF is matched by location and composite start date. For a three-product comparison, set `REFERENCE_TABLE` to a table with unique `row_key` values and mean daily `VNP17_GPP`. A key joins the site ID and UTC start time in milliseconds with a vertical bar. Comparisons use the records available for every selected product.

Steps 4–7 export predictions and metrics to `GPP_steps`. The metric `R2` is the squared Pearson correlation. Bias is mean predicted GPP minus observed GPP. RMSE, MAE and bias are expressed in g C m⁻² d⁻¹.

### Step 8 · Global mapping

Once the project folders and output collection are configured, set `MAP_YEAR` and run Step 8. The script lists all completed eight-day intervals for that year, starting with the most recent. It skips images already in the output collection, queued or running exports and periods with incomplete inputs. Start the resulting exports in the **Tasks** tab. Clear stale unsubmitted entries before running Step 8 again. Intervals begin on 1 January and advance by eight days. The last interval ends at the start of the following year. Each configuration uses its own production parameters and fitted estimation head. The uncertainty factors come from Step 5.

For each period the script selects the complete Suomi-NPP input series when available and otherwise checks NOAA-21. It records the platform in `input_sensor`. The model uses the fitted parameters directly when the input platform changes. Mapping uses the static S4 soil image. The original tower soil properties remain part of the fitted model.

**Annual Pin parameters.** Step 8 first creates `PIN11_YYYY` in `WORK_FOLDER`. Start the export under **Tasks** and run Step 8 again when it finishes. The year identifies the most recent MCD12Q1 land-cover map available for the requested period. Several years of GPP can therefore share one parameter image. Allow space for eleven double-precision bands on the native grid.

Each land pixel stores the eleven parameters from the applicable network. The Main network uses soil, elevation and land cover. The Fallback network uses soil and elevation. The script checks the source versions, grid, band order and sample values before reusing the image. Keep each independent fit in its own folder.

For every eight-day period, the script combines those parameters with the current satellite and meteorological predictors to calculate the light, efficiency and product features. The RF, GBDT and SVR predictions determine GPP and calibrated spread. The `pin_grid_asset` and `pin_grid_year` properties identify the grid used for each map.

Step 8 writes each `PIN_GPP_YYYYMMDD` image to your own `IMAGE_COLLECTION`. Published maps remain available through [PinFlux.js](PinFlux.js). The [band definitions](#reading-the-maps) describe the units and quality bits.
