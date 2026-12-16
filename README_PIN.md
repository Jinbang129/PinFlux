# Reproducing PinFlux

[Product description](README.md) · [Code and data guide (PDF)](PinFlux_Code_and_Data_Guide.pdf) · [Earth Engine JavaScript](PinFlux_Step1_8.js)

The analysis starts from the archived tower records and their matched predictors. Python fits the Pin module locally. Google Earth Engine computes the three Pin features, fits the estimation head and generates the evaluation tables and maps.

## Access and software

For maps, run [PinFlux.js](PinFlux.js). For the interactive interface, open [PinFlux Explorer](https://globalecology-486921.projects.earthengine.app/view/globalecology) or run [the application source](PinFlux_Explorer.js). These options require no model fitting.

Use [PinFlux_Step1_8.js](PinFlux_Step1_8.js) in the [Earth Engine Code Editor](https://code.earthengine.google.com/) to follow the analysis. The table below gives the source paths relative to `projects/globalecology-486921/assets/`.

| Source | Asset |
| --- | --- |
| Site inventory | `PinFlux_EC_sites_summary_261215` |
| Eight-day tower GPP for the Explorer | `PinFlux_EC_GPP_8day_chart_261215` |
| Droughts and heatwaves | `PinFlux_Explorer_events_261215` |
| Record identifiers and seeded partition | `all_sites_8day_outputs_gpp_8day_for_gee_v2_260918_8/Step3_siteIGBP_delta_precip8_fresh_siteid` |
| Soil properties and source flags | `GPP_inputs_static/soilgrids_mean_30cm_staged_v9_axis_gpp_sites_v2` |
| Surface temperature coefficients and climatology | `all_sites_8day_outputs/LstTskinFit_AllYears` and `meteologic_images` |

## Steps 1–3 · Observations and predictors

Set `CURRENT_STEP` to the desired number. The first two steps report annual counts from the source inventories. Step 1 summarizes 186,758 tower records and displays observations from the screened Explorer series. Step 2 summarizes 138,231 matched observations and shows example predictor records. These inventories precede the quality and site filters.

Steps 3–8 require the study input tables. Set `INPUT_FOLDER` to an authorized folder containing `Main` and `Fallback`. These inputs contain site-level observations subject to the terms of their original archives. The tables are separate from the map and Explorer datasets.

Main contains the matched predictors with one-month precipitation, site classes, quality flags, site partitions, `row_key` and `_source_feature_id`. Fallback retains the reserved observations, their locations and the original `record_id` used to identify each row. Step 3 applies the site-reported class, the 0.90 quality threshold and direct-observation criteria.

For an independent run, create an empty folder and an image collection in your own project. Set `WORK_FOLDER` and `IMAGE_COLLECTION` to their full asset paths without a trailing slash. Use a separate folder for each model fit. Earth Engine lists export tasks under **Tasks**. Start the tasks for the selected step, wait for completion, then run the same step again to use the saved outputs. A step can generate multiple sets of dependent tasks.

Step 3 writes the reserved Fallback samples to the working folder and creates a Google Drive export for `Tower0920_261216_Step3_Main.csv` in `GPP_steps`. Keep the identifiers as strings. Run Step 5 before Steps 7 and 8 to obtain the uncertainty factors.

## Local fitting · Pin module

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

## Steps 4–7 · Evaluation and uncertainty

**Step 4** measures performance on held-out records. The seeded draw uses the archived record identifiers. Observations from the same site can occur in both subsets.

**Step 5** compares random forest, gradient-boosted decision trees, support vector regression and a regression tree. The first three form the ensemble. For each configuration, an internal 80/20 record split estimates the ensemble weights. The three learners are then refitted on the full training population. Their hyperparameters remain fixed across the subsequent analyses.

The table ending in `S5_alpha` contains the factors that convert ensemble spread to calibrated uncertainty. Main uses one factor per tower class. Fallback uses one pooled factor from 115 records at one reserved site. Another three sites provide 504 independent Fallback observations. These four sites are excluded from fitting both configurations.

**Step 6** evaluates transfer to later years. Set `TEMPORAL_SPLIT_YEAR` to each year from 2013 through 2025 and use the corresponding local network parameters.

**Step 7** evaluates transfer to independent sites. MOD17A2HGF is matched by location and composite start date. For a three-product comparison, set `REFERENCE_TABLE` to a table with unique `row_key` values and mean daily `VNP17_GPP`. A key joins the site ID and UTC start time in milliseconds with a vertical bar. Comparisons use the records available for every selected product.

Steps 4–7 export predictions and metrics to `GPP_steps`. The metric `R2` is the squared Pearson correlation. Bias is mean predicted GPP minus observed GPP. RMSE, MAE and bias are expressed in g C m⁻² d⁻¹.

## Step 8 · Global mapping

Set `MAP_YEAR` and `MAP_DATES` to a year and its composite start dates. Intervals begin on 1 January and advance by eight days. The last interval ends at the start of the following year. Each configuration uses its own production parameters and fitted estimation head. The uncertainty factors come from Step 5.

For each period the script selects the complete Suomi-NPP input series when available and otherwise checks NOAA-21. It records the platform in `input_sensor`. The model uses the fitted parameters directly when the input platform changes. Soil properties come from the shared static image.

Step 8 writes each `PIN_GPP_YYYYMMDD` image to your own `IMAGE_COLLECTION`. Published maps remain available through [PinFlux.js](PinFlux.js). The [band definitions](README.md#reading-the-maps) describe the units and quality bits.
