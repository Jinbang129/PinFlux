// PinFlux | Global terrestrial gross primary productivity
// Google Earth Engine · Native VIIRS grid · Eight-day intervals

// Study design
var CURRENT_STEP = 8;                // Steps 1–8
var TEMPORAL_SPLIT_YEAR = 2019;      // Step 6, first year of evaluation (2013–2025)
var MAP_YEAR = 2026;                 // Step 8, all eligible intervals, newest first
// Use a separate folder for each independent reproduction.
var WORK_FOLDER = '';                // projects/your-project/assets/PinFlux_work
var IMAGE_COLLECTION = '';           // projects/your-project/assets/PinFlux_maps
var PARAMETER_FOLDER = '';           // Folder containing independently fitted Pin11_parameters_* tables
var REFERENCE_TABLE = '';            // Optional Step 7 table with row_key and VNP17_GPP

// Data selection and reproducibility
var GPP_threshold_QC_TRAIN = 0.90;
var GROUP = { TRAIN: 0, VAL: 2, TEST: 1 };
var EXPERIMENT_SEED = 8;
var ENSEMBLE_CALIBRATION_SEED = EXPERIMENT_SEED + 100002;
var STEP_TAG = 'Tower0920_261216';
var SENSOR = 'Suomi-NPP';
var EXPORT_CSV_FOLDER = 'GPP_steps';
var PIN_GRID_FOLDER = WORK_FOLDER;
var FIT_BATCH_SIZE = 2;             // Table and classifier checkpoints
var submitted = 0;

// The reserved Fallback sites have separate calibration and evaluation groups.
var FB_GROUP = { CAL: 1, TEST: 2 };

// =============================================================================
// Data sources and output locations
// =============================================================================

var VERSION = 'PIN11_TOWER0920_v1',
  PROJECT = 'globalecology-486921';
var STUDY = 'projects/' + PROJECT + '/assets/PinFlux_paper';
var READ_ROOT = 'projects/' + PROJECT + '/assets/';
var INPUT_FOLDER = '';  // Main and Fallback predictor tables
var ARCHIVE_COUNTS = {
  "Tower": {
    "2012": 10295,
    "2013": 11355,
    "2014": 12149,
    "2015": 12198,
    "2016": 13292,
    "2017": 13262,
    "2018": 14283,
    "2019": 17180,
    "2020": 16519,
    "2021": 15709,
    "2022": 15766,
    "2023": 16151,
    "2024": 15838,
    "2025": 2761
  },
  "Predictors": {
    "2012": 7586,
    "2013": 8200,
    "2014": 8646,
    "2015": 9070,
    "2016": 9950,
    "2017": 9895,
    "2018": 10531,
    "2019": 12065,
    "2020": 12237,
    "2021": 11736,
    "2022": 11819,
    "2023": 12119,
    "2024": 12399,
    "2025": 1978
  }
};
function countByYear(label) {
  var values = ARCHIVE_COUNTS[label];
  print('Records by year', values);
  print('Total records', Object.keys(values).reduce(function (n, year) {
    return n + values[year];
  }, 0));
}
function outputPath(value) {
  return /^projects\/[^/]+\/assets\/[a-zA-Z0-9_\/-]+$/.test(value) &&
    value.indexOf(READ_ROOT) !== 0 && !/\/$/.test(value);
}
var ASSET = {
  output: IMAGE_COLLECTION,
  mappingSoil: READ_ROOT + 'GPP_inputs_static/soilgrids_30cm_S4_1km_r10_i5_depth',

  source:
    'projects/' +
    PROJECT +
    '/assets/all_sites_8day_outputs_gpp_8day_for_gee_v2_260918_8/Step3_siteIGBP_delta_precip8_fresh_siteid',
  baseline: INPUT_FOLDER + '/Main',

  soil:
    'projects/' + PROJECT + '/assets/GPP_inputs_static/soilgrids_mean_30cm_staged_v9_axis_gpp_sites_v2',
  lstFit: 'projects/' + PROJECT + '/assets/all_sites_8day_outputs/LstTskinFit_AllYears',

  climatology: 'projects/' + PROJECT + '/assets/meteologic_images'
};

var PATHS = {step8_asset_out: ASSET.output};
var indexFolder = WORK_FOLDER + '/PinFlux_';
ASSET.parameters = (PARAMETER_FOLDER) + '/Pin11_parameters';
ASSET.fallbackSource = INPUT_FOLDER + '/Fallback';
ASSET.reserved = indexFolder + 'Fallback_Precip1mo';
// For each fit, the record count and SHA-256 digests identify the records and sites.
var EXPECTED_FITS = {
  "development": [81417, "c07a0b77958fe9c911b79cf880ed386f2f18590fad04de7f127fd0b25747eb1c", "e6688a317a1c2894d7f3cabd8aa9e91453ca4d95f34e3012fc2e58dfa9e4a6d3"],
  "independent_test": [93817, "a4136bfd4c834df9c51c9facf7c6aa90c7e2e5c059b21e590350296256a239b5", "a72b874495412bfc9d37a5db98f8791d478b600330888ab4985ac6dd13e35c7d"],
  "record_split": [84859, "7b6f5dccf6323ae50d0624ffc14194896b7943fc81f9e8d2c9ffa51dcae63aaa", "bf19714c7367b10990c1e2109cd025c82d4c166b915385591e0ded34cf48bca5"],
  "production": [106008, "1d7b48788757e0b943507cfbccec8565f505b407201c2486639e41c285500252", "8cbb7efaa63eb558a870b4e7c110760b4c5572c73fe633d2848b95eec62890e4"],
  "temporal_2013": [5754, "d23f9d6c511cedc952e620090630f768bc2c1b3558c798fce3031a7a2c56e6e7", "0aa1f416e19ff9cd527132445140427fb3f857468dd0638068bf7cd57e7fe787"],
  "temporal_2014": [12051, "e843018cc4da2252151b43837a926fb8be15570c2f059b5da3ea078f0e50bd1a", "bae26e5b424aa053963c560f92db51f3e342df7be6b6aa9387b83cfc38bd8ed1"],
  "temporal_2015": [18725, "708e3e5510daa616d5467383fbe3ea49a1a785ee3e78ab1eb06ac08517964ead", "2f4bf4c8f410f23ff3357e0766cf872190f39c7b5a2699269140c559a145cb45"],
  "temporal_2016": [25769, "e460cde244b64a2d3729e0fcbae0b11b97356da20f0691460088501a533eb278", "0bbce9c00b8322264092e45e0be09928df80cc65be9b6708270b066bd4ad4e6a"],
  "temporal_2017": [33507, "042c0ae8fb57ec6c8d2fd811895550ca46de7f094297dca53cb8811a4466acbc", "0980d181044d04a3c8de1631ad01c88710cc99042a551eb27aef3047532f4751"],
  "temporal_2018": [41297, "52a8c6a2806c66459e2d933ef682808dc188cc102de81f828a7ef0082a4ac502", "0b6c7ac62e6fd4c23f5470ad30ab155aa03bf9b5e64677942be4db33bf8fec88"],
  "temporal_2019": [49531, "735df8702df246aae3e2921c9ce1dce9046becea2a4f79f5557e18b507ffc5e9", "6b66af14b7d3dedd11be46bd27ecb7933e458abedddf5df44941d8b761708b3b"],
  "temporal_2020": [59015, "cee863552c22bb08bcf2940b5cc8c76e264e66a47d86f2350b0454db5ac1bfbe", "1adf95250d4ede477aa02c3bed0c7378db795fc1b62fd01e21d6e8d2f9e51765"],
  "temporal_2021": [68545, "24661b42c2ac3ab011712b9f9260ddefdceadb95db5b579a319d877d31caf28c", "01c9bc6444337307b56c94c34e4d9903244dc74cff2a58278f12d2a9b10fd36d"],
  "temporal_2022": [77475, "cae371d5dff20195c208c19ff0fca29a9f26a2f3fbba19476b6ede973dacaaed", "e8d1e8f421c994eec40744640f79e15c948aae2b45f8481f5b6a50e96fdf0797"],
  "temporal_2023": [86015, "535c2096ba48d7e0d617f49ab013d619cde4e13c0ca7a990d4afc13dd7e0083c", "f3f528f41475dac9f01addb630c00b71342fb05cd624dbec98ef6eb2d774ecf7"],
  "temporal_2024": [95004, "4cf95c6a043c7bd9c2c5b3d8366a5b29496b0fd44c8ed186bbf6fd562575c395", "5d769633db343cb047c02a32b8afe7ee027e917658fdd32feec5309ce5e4c187"],
  "temporal_2025": [104388, "c411aa1433cb4df0d11082a510c6ea56abfcea290dced6c4b54f08fdc6418824", "8cbb7efaa63eb558a870b4e7c110760b4c5572c73fe633d2848b95eec62890e4"]
};

// =============================================================================
// Predictors and model settings
// =============================================================================

var OUTPUT_BAND = 'GPP_NT_VUT_REF',
  FILL_VALUE = -9999,
  MAX_SOLAR_ZENITH = 85;
var IGBP_VALS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14];
var IGBP_ONE_HOT_BANDS = IGBP_VALS.map(function (n) {
  return 'IGBP_' + n;
});
var RAW_INPUTS = [
  'EVI2_idx',
  'NDWI_idx',
  'SR_Wm2',
  'LST_Day_K',
  'LST_Night_K',
  'VPD_kPa',
  'Precip_1mo',
  'SM_0_100cm',
  'SOC_30cm',
  'Nitrogen_30cm',
  'Texture_30cm',
  'ELEV_m',
  'EVI2_delta_1period',
  'Precip_mm'
];
var QC_INPUTS = [
  'QC_VIIRS_REAL',
  'QC_EVI2_DELTA_DIRECT',
  'QC_LST_VALID',
  'QC_SOIL_VALID',
  'QC_ERA5_VALID',
  'QC_P1_ORIGINAL',
  'SOIL_HAS_DATA'
];
var ERA5 = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR');
var GRID = ee.ImageCollection('NASA/VIIRS/002/VNP09H1').first().select('SurfReflect_I1').projection();
var WATER_MASK = ee.Image('MODIS/006/MOD44W/2015_01_01').select('water_mask');
var CLIMATOLOGY_COL = ee.ImageCollection(ASSET.climatology);
var VIIRS_REF_COL = ee.ImageCollection(
  SENSOR === 'Suomi-NPP' ? 'NASA/VIIRS/002/VNP09H1' : 'NASA/VIIRS/002/VJ209H1'
);
var LST_DAY = ee.ImageCollection(
  SENSOR === 'Suomi-NPP' ? 'NASA/VIIRS/002/VNP21A1D' : 'NASA/VIIRS/002/VJ221A1D'
);
var LST_NIGHT = ee.ImageCollection(
  SENSOR === 'Suomi-NPP' ? 'NASA/VIIRS/002/VNP21A1N' : 'NASA/VIIRS/002/VJ221A1N'
);
var EVI2_DELTA_BAND = 'EVI2_delta_1period';
var INPUT_BANDS_MAIN = RAW_INPUTS.concat(IGBP_ONE_HOT_BANDS, [
  'PinMain_light',
  'PinMain_eff',
  'PinMain_product'
]);
var INPUT_BANDS_FALLBACK = RAW_INPUTS.concat([
  'PinFallback_light',
  'PinFallback_eff',
  'PinFallback_product'
]);

var ROUTES = ['Main', 'Fallback'];
var KEY_FIELDS = [
  'row_key',
  '_source_feature_id',
  'site_id',
  'Start_Date',
  'Split_Group',
  'Model_Route',
  'Tower_IGBP', 'IGBP_code_used', 'Pixel_IGBP',
  OUTPUT_BAND
];

// The estimation head uses RF, GBDT and epsilon-SVR. CART provides a fourth benchmark.

var MODEL_PARAMS = {
  RF: {
    numberOfTrees: 130,
    minLeafPopulation: 6,
    variablesPerSplit: 7,
    bagFraction: 0.7,
    maxNodes: 2048,
    seed: 35
  },
  GBDT: {
    numberOfTrees: 180,
    shrinkage: 0.14,
    samplingRate: 1,
    maxNodes: 31,
    loss: 'LeastSquares',
    seed: 35
  },

  SVM: {
    svmType: 'EPSILON_SVR',
    kernelType: 'RBF',
    gamma: 0.2,
    cost: 4,
    lossEpsilon: 0.1,
    shrinking: true
  },

  CART: { minLeafPopulation: 5, maxNodes: 200 }
};
// The order of the three predictions is shared by the table and image outputs.
var ENSEMBLE_CONFIG = { RF_COUNT: 1, GBDT_COUNT: 1, SVM_COUNT: 1, CART_COUNT: 0 };
var MEMBERS = ['RF', 'GBDT', 'SVM', 'CART'].filter(function (k) {
  return ENSEMBLE_CONFIG[k + '_COUNT'] === 1;
});
check(
  MEMBERS.join(',') === 'RF,GBDT,SVM' && ENSEMBLE_CONFIG.CART_COUNT === 0,
  'Expected ensemble order RF, GBDT, SVR.'
);

// =============================================================================
// PinFlux workflow
// =============================================================================

// Each fitting population has its own pair of locally fitted Pin networks.
// The estimation head uses a separate record split to estimate ensemble weights.

function requireMappingSoil() {
  var info = metadata(ASSET.mappingSoil), p = info && info.properties;
  check(p && p.soil_static_version === 'soilgrids_30cm_S4_1km_r10_i5_depth' && p.build_stage === 'final' &&
    p.profile_weight === 'thickness' && Number(p.grid_m) === 1000 &&
    Number(p.radius_pixels) === 10 && Number(p.iterations) === 5 && p.validation === 'passed',
    'Step 8 requires the verified S4 soil image.');
}

function runSelectedStep() {
  if (CURRENT_STEP >= 3 && !INPUT_FOLDER) {
    print('Set INPUT_FOLDER to the study tables described in README.md.');
    return;
  }
  if (CURRENT_STEP >= 4 && !outputPath(WORK_FOLDER)) {
    print('Set WORK_FOLDER to a writable folder in your own project.');
    return;
  }
  if (CURRENT_STEP === 8 && !outputPath(IMAGE_COLLECTION)) {
    print('Set IMAGE_COLLECTION to a writable image collection in your own project.');
    return;
  }
  if (CURRENT_STEP >= 4 && !PARAMETER_FOLDER) {
    print('Set PARAMETER_FOLDER to the folder containing the fitted Pin tables.');
    return;
  }


  // =============================================================================
  // STEP 1  Tower observations and site metadata
  // =============================================================================

  if (CURRENT_STEP === 1) {
    countByYear('Tower');
    var observations = ee.FeatureCollection(READ_ROOT + 'PinFlux_EC_GPP_8day_chart_261215');
    print('Tower GPP available in Explorer', observations.limit(5));
  }

  // =============================================================================
  // STEP 2  Predictors matched to tower observations
  // =============================================================================
  else if (CURRENT_STEP === 2) {
    countByYear('Predictors');
    print('Matched predictor records', table(ASSET.source).limit(5));
    requireAsset(ASSET.soil);
    requireAsset(ASSET.lstFit);
    print('Soil properties and quality flags', ee.Image(ASSET.soil).bandNames());
  }

  // =============================================================================
  // STEP 3  Quality criteria and site partitions
  // =============================================================================
  else if (CURRENT_STEP === 3) {
    verifySources();
    var main = eligibleRecords();

    var groups = [0, 2, 1].map(function (g) {
      return main.filter(ee.Filter.eq('Split_Group', g));
    });
    var sets = groups.map(function (fc) {
      return ee.List(fc.aggregate_array('site_id')).distinct();
    });
    var summary = ee
      .Dictionary({
        main: main.size(),
        unique: main.aggregate_count_distinct('row_key'),
        n: groups.map(function (fc) {
          return fc.size();
        }),
        sites: sets.map(function (s) {
          return s.size();
        }),
        unique_sites: main.aggregate_count_distinct('site_id')
      })
      .getInfo();
    check(
      summary.unique === summary.main &&
        summary.unique_sites === summary.sites[0] + summary.sites[1] + summary.sites[2],
      'Duplicate keys or overlapping site groups'
    );
    check(summary.main === 106008 && summary.n.join(',') === '81417,12400,12191' &&
          summary.sites.join(',') === '441,58,58', 'Record or site counts differ from the study partitions.');
    print('Main observations by group (training, validation, test)', summary);
    if (WORK_FOLDER) {
      check(outputPath(WORK_FOLDER), 'Use a writable folder in your own project.');
      if (!saveTable(ASSET.reserved, prepareFallback)) return;
      auditReserved();
    }

    // The local fitting table preserves the site identifiers and the Step 4 record draw.
    Export.table.toDrive({
      collection: addRecordDraws(main, 'record_split').map(towerRow).map(function (f) {
        return f.set('rrp_seed', EXPERIMENT_SEED);
      }),
      description: STEP_TAG + '_Step3_Main',
      selectors: KEY_FIELDS.concat(RAW_INPUTS, QC_INPUTS,
        ['IGBP_source', 'NEE_VUT_REF_QC', 'rrp_test', 'rrp_seed']),
      fileFormat: 'CSV',
      folder: EXPORT_CSV_FOLDER
    });
  }

  // =============================================================================
  // STEP 4  Random record partition
  // =============================================================================
  else if (CURRENT_STEP === 4) {
    // The evaluation records are excluded before the split for ensemble weighting.

    var rrp = openStage(4);
    if (!rrp) return;
    var training4 = rrp.main.filter(ee.Filter.eq('rrp_test', 0));
    var holdout4 = rrp.main.filter(ee.Filter.eq('rrp_test', 1));
    var pool4 = splitForWeights(rrp, training4, holdout4);
    if (prepareEnsemble(pool4, rrp.specs)) stepResults(pool4);
  }

  // =============================================================================
  // STEP 5  Model comparison and uncertainty calibration
  // =============================================================================
  else if (CURRENT_STEP === 5) {
    // Both configurations use the same training sites. Fallback excludes land-cover indicators.

    var development = openStage(5);
    if (!development) return;
    var training5 = development.main.filter(ee.Filter.eq('Split_Group', GROUP.TRAIN));
    var validation5 = development.main.filter(ee.Filter.eq('Split_Group', GROUP.VAL));
    var reserved5 = development.fallback.filter(ee.Filter.eq('Split_Group', FB_GROUP.CAL));
    var pool5 = splitForWeights(development, training5, validation5, reserved5);
    if (!prepareEnsemble(pool5, development.specs)) return;
    // CART is a comparison model. Only RF, GBDT and SVR enter the ensemble.
    var cartReady = saveTable(indexFolder + pool5.tag + '_CART', function () {
      return cartValidation(pool5);
    });
    var calibrationReady = saveTable(calibrationId(), function () {
      return fitCalibration(pool5);
    });
    if (cartReady && calibrationReady) stepResults(pool5);
  }

  // =============================================================================
  // STEP 6  Temporal evaluation
  // =============================================================================
  else if (CURRENT_STEP === 6) {
    // The boundary separates earlier training years from subsequent evaluation years.

    var temporal = openStage(6, TEMPORAL_SPLIT_YEAR);
    if (!temporal) return;
    var boundary = TEMPORAL_SPLIT_YEAR + '-01-01';
    var training6 = temporal.main.filter(ee.Filter.lt('Start_Date', boundary));
    var future6 = temporal.main
      .filter(ee.Filter.gte('Start_Date', boundary))
      .filter(ee.Filter.lt('Start_Date', '2026-01-01'));
    // Both parts of the inner weight split precede the temporal boundary.
    var pool6 = splitForWeights(temporal, training6, future6);
    if (prepareEnsemble(pool6, temporal.specs)) stepResults(pool6);
  }

  // =============================================================================
  // STEP 7  Independent site evaluation
  // =============================================================================
  else if (CURRENT_STEP === 7) {
    // Group 1 remains independent of model fitting and uncertainty calibration.

    var independent = openStage(7);
    if (!independent) return;
    var training7 = independent.main.filter(ee.Filter.inList('Split_Group', [GROUP.TRAIN, GROUP.VAL]));
    var test7 = independent.main.filter(ee.Filter.eq('Split_Group', GROUP.TEST));
    var reserved7 = independent.fallback.filter(ee.Filter.eq('Split_Group', FB_GROUP.TEST));
    var pool7 = splitForWeights(independent, training7, test7, reserved7);
    if (!prepareEnsemble(pool7, independent.specs)) return;
    if (!exists(calibrationId())) return;

    stepResults(pool7);
  }

  // =============================================================================
  // STEP 8  Global GPP and uncertainty on the VIIRS grid
  // =============================================================================
  else if (CURRENT_STEP === 8) {
    // Both configurations use all eligible Main observations for mapping.

    requireMappingSoil();
    var production = openStage(8);
    if (!production) return;
    var pool8 = splitForWeights(production, production.main, ee.FeatureCollection([]));
    if (!prepareEnsemble(pool8, production.specs)) return;
    if (!exists(calibrationId())) return;

    mapPeriods(pool8, production.specs);
  } else throw new Error('CURRENT_STEP must be an integer from 1 through 8');
}

// =============================================================================
// Earth Engine assets and exports
// =============================================================================

function metadata(id) {
  try {
    return ee.data.getAsset(id);
  } catch (e) {
    var message = String(e);
    if (/not found|does not exist/i.test(message)) return null;
    throw e;
  }
}
function requireAsset(id) {
  if (!metadata(id)) throw new Error('Required asset unavailable: ' + id);
}

function taskList() {
  var r = ee.data.getTaskList();
  return Array.isArray(r) ? r : r.tasks || [];
}
function exportTable(rows, id, description) {
  if (metadata(id) || activeDescriptions()[description]) return;
  var safeRows = ee.FeatureCollection(rows).map(function (f) {

    return ee.Feature(
      ee.Algorithms.If(
        ee.Algorithms.IsEqual(f.geometry(), null),
        ee
          .Feature(ee.Geometry.Point([0, 0]), f.toDictionary())
          .set('record_geometry', 'NONSPATIAL_SENTINEL'),
        f
      )
    );
  });
  Export.table.toAsset({ collection: safeRows, assetId: id, description: description });
}
function bandsFor(route) {
  return route === 'Main' ? INPUT_BANDS_MAIN : INPUT_BANDS_FALLBACK;
}

function cacheId(purpose) {
  return indexFolder + 'PinFeatures_' + purpose;
}
function parameterTable(purpose) {
  return ASSET.parameters + '_' + purpose;
}

var OUTPUT_NAMES = {
  step4_test_table: 'Step4_RecordSplit_Test_Result_Final',
  step4_metrics_table: 'Step4_RecordSplit_Metrics_Report',
  step5_single_model_table: 'Step5_{model}_Validation_Details',
  step5_ensemble_table: 'Step5_Ensemble_Validation_Details',
  step5_metrics_table: 'Step5_Model_Benchmark_Report_Detailed',
  step6_test_table: 'Step6_Temporal_Val_Result_{year}',
  step6_metrics_table: 'Step6_Temporal_Metrics_Report_{year}',
  step7_test_table: 'Step7_Test_Ensemble_vs_MODIS_With_Uncertainty',
  step7_metrics_table: 'Step7_All_Model_Metrics_Report'
};

function formatOutputName(template, vars) {
  var name = template;
  vars = vars || {};
  Object.keys(vars).forEach(function (k) {
    name = name.replace(new RegExp('\\{' + k + '\\}', 'g'), vars[k]);
  });
  return name;
}

function check(cond, msg) {
  if (!cond) throw new Error(msg);
}
function table(id) {
  requireAsset(id);
  return ee.FeatureCollection(id);
}
function exists(id) {
  return !!metadata(id);
}
// Only nonspatial summaries use this storage point. Station rows keep their coordinates.
function summaryRecord(properties) {
  return ee
    .Feature(ee.Geometry.Point([0, 0]), properties)
    .set('record_geometry', 'NONSPATIAL_SENTINEL');
}

function jobName(id) {
  return 'PIN_' + id.split('/').pop();
}

function room() {
  return CURRENT_STEP === 8 || submitted < FIT_BATCH_SIZE;
}
function saveTable(id, makeRows) {
  if (exists(id)) return true;

  if (!room() || activeDescriptions()[jobName(id)]) return false;

  var rows = ee.FeatureCollection(makeRows());

  exportTable(rows, id, jobName(id));
  submitted++;

  return false;
}

function activeDescriptions() {
  var set = {};
  taskList().forEach(function (t) {
    if (['READY','PENDING','RUNNING','CANCEL_REQUESTED','CANCELLING'].indexOf(t.state) >= 0) {
      set[t.description] = true;
      (t.destination_uris || []).forEach(function (uri) {
        var dest = decodeURIComponent(uri).split('/').pop();
        if (/^PIN_GPP_[0-9]{8}$/.test(dest)) set[dest] = true;
      });
    }
  });
  return set;
}

// =============================================================================
// Observation quality and land-cover labels
// =============================================================================

function siteKey(f) {
  var text = ee.Date(f.get('Start_Date')).format('yyyy-MM-dd');
  return f
    .set('Start_Date', text)
    .set('row_key', ee.String(f.get('site_id')).cat('|').cat(ee.Date(text).millis().format('%d')));
}
// Tower metadata define the IGBP indicators for fitting and evaluation.
var IGBP_NAMES = ['', 'ENF', 'EBF', 'DNF', 'DBF', 'MF', 'CSH', 'OSH', 'WSA',
                  'SAV', 'GRA', 'WET', 'CRO', 'URB', 'CVM', 'SNO', 'BSV', 'WAT'];
function verifySources() {
  function frozen(id, time) {
    var meta = metadata(id);
    check(meta && (meta.updateTime ? meta.updateTime === time :
          Math.floor(Number(meta.version) / 1000) === Date.parse(time.slice(0, 23) + 'Z')),
          'Missing or changed input: ' + id);
  }
  frozen(ASSET.source, '2026-09-19T03:39:02.964576Z');
  requireAsset(ASSET.baseline);
  requireAsset(ASSET.fallbackSource);
}

function towerRow(f) {
  var names = ee.List(IGBP_NAMES);
  var code = ee.Number(names.indexOf(f.get('IGBP_code_used')));
  var out = f.set('Tower_IGBP', code)
    .set('Model_Route', ee.Algorithms.If(ee.List(IGBP_VALS).contains(code), 'Main', 'Fallback'));
  IGBP_VALS.forEach(function (n) { out = out.set('IGBP_' + n, code.eq(n).int()); });
  return out;
}

function directRows(fc) {
  var rows = fc.filter(ee.Filter.eq('IGBP_source', 'SITE'))
    .filter(ee.Filter.gte('NEE_VUT_REF_QC', GPP_threshold_QC_TRAIN))
    .filter(ee.Filter.notNull(RAW_INPUTS.concat([OUTPUT_BAND, 'IGBP_code_used', 'site_id',
      'Start_Date', 'row_key', '_source_feature_id', 'Split_Group'])));
  QC_INPUTS.forEach(function (n) { rows = rows.filter(ee.Filter.eq(n, 1)); });
  return rows.filter(ee.Filter.gt('Precip_1mo', FILL_VALUE + 1));
}
function eligibleRecords() {
  return directRows(table(ASSET.baseline).filter(ee.Filter.eq('Model_Domain', 'MAIN')))
    .filter(ee.Filter.inList('IGBP_code_used', IGBP_VALS.map(function (code) { return IGBP_NAMES[code]; })));
}

// Both configurations use the same soil image and precipitation window.

function fallbackRows() {
  return table(ASSET.fallbackSource).filter(ee.Filter.eq('Model_Domain', 'FALLBACK'))
    .filter(ee.Filter.inList('Split_Group', [FB_GROUP.CAL, FB_GROUP.TEST]))
    .filter(ee.Filter.inList('IGBP_code_used', ['URB', 'SNO', 'BSV']))
    .filter(ee.Filter.gte('NEE_VUT_REF_QC', GPP_threshold_QC_TRAIN))
    .map(function (f) {
      return siteKey(f).set('_source_feature_id', ee.String('fb_').cat(ee.String(f.get('record_id'))))
        .set('Pixel_IGBP', ee.List(IGBP_NAMES).indexOf(f.get('IGBP_code_modis')))
        .set('weight_holdout', -1).set('rrp_test', -1);
    });
}
function sampleFallback(rows) {
  var soilNames = ['SOC_30cm', 'Nitrogen_30cm', 'Texture_30cm', 'QC_SOIL_VALID', 'SOIL_HAS_DATA'];
  var soil = ee.Image(ASSET.soil).select(soilNames);
  var keep = ee.Feature(rows.first()).propertyNames().remove('system:index')
    .removeAll(soilNames.concat(['Precip_1mo', 'QC_P1_ORIGINAL', 'Precip_3mo']));
  var dates = ee.List(rows.aggregate_array('Start_Date')).distinct().sort();
  var samples = ee.FeatureCollection(dates.map(function (text) {
    var day = ee.Date(text);
    var p = ERA5.filterDate(day.advance(-1, 'month'), day).select('total_precipitation_sum')
      .sum().multiply(1000).rename('Precip_1mo').setDefaultProjection(ERA5.first().projection());
    return soil.addBands(p).addBands(p.mask().unmask(0).rename('QC_P1_ORIGINAL'))
      .unmask(FILL_VALUE, false).sampleRegions({collection: rows.filter(ee.Filter.eq('Start_Date', text)),
        properties: keep, projection: GRID, geometries: true, tileScale: 4});
  })).flatten();
  return directRows(samples).map(towerRow).filter(ee.Filter.inList('Tower_IGBP', [13, 15, 16]));
}
function prepareFallback() { return sampleFallback(fallbackRows()); }
function auditReserved() {
  var rows = table(ASSET.reserved);
  var cal = rows.filter(ee.Filter.eq('Split_Group', FB_GROUP.CAL));
  var test = rows.filter(ee.Filter.eq('Split_Group', FB_GROUP.TEST));
  var info = ee.Dictionary({n: rows.size(), unique: rows.aggregate_count_distinct('row_key'),
    cal: cal.aggregate_histogram('site_id'), test: test.aggregate_histogram('site_id'),
    groups: rows.aggregate_histogram('Split_Group'), classes: rows.aggregate_histogram('Tower_IGBP')}).getInfo();
  check(info.unique === info.n && Object.keys(info.cal).every(function (s) { return s === 'US-ADR'; }) &&
    Object.keys(info.test).every(function (s) { return ['CN-HUZ', 'CN-WNB', 'NO-FNS'].indexOf(s) >= 0; }),
    'Unexpected Fallback partition or duplicate records.');

}

function stageRows(purpose) {
  var rows = addRecordDraws(eligibleRecords(), purpose).map(towerRow);
  if (purpose === 'development' || purpose === 'independent_test') {
    return rows.merge(table(ASSET.reserved));
  }
  return rows;
}

// The source identifier preserves each record assignment after quality filtering.

function addRecordDraws(rows, purpose) {
  var source = table(ASSET.source),
    training = source,
    blocks = [];
  function block(subset, test, weight) {
    var keys = subset.aggregate_array('system:index');
    blocks.push(
      rows.filter(ee.Filter.inList('_source_feature_id', keys)).map(function (row) {
        return row.set('rrp_test', test).set('weight_holdout', weight);
      })
    );
  }
  if (purpose === 'record_split') {
    var rrp = source.randomColumn('record_rng', EXPERIMENT_SEED);
    training = rrp.filter(ee.Filter.lt('record_rng', 0.8));
    block(rrp.filter(ee.Filter.gte('record_rng', 0.8)), 1, -1);
  }
  var field = purpose.indexOf('temporal_') === 0 ? '_s6_weight_split' : '_pipe_split';
  var weights = training.randomColumn(field, ENSEMBLE_CALIBRATION_SEED);
  block(weights.filter(ee.Filter.lt(field, 0.8)), 0, 0);
  block(weights.filter(ee.Filter.gte(field, 0.8)), 0, 1);
  return ee.FeatureCollection(blocks).flatten();
}

// =============================================================================
// Satellite observations, climate and soil properties
// =============================================================================

function getEightDayEndExclusive(startDate) {
  var start = ee.Date(startDate);
  var nominalEnd = start.advance(8, 'day');
  var nextYearStart = ee.Date.fromYMD(start.get('year'), 1, 1).advance(1, 'year');
  return ee.Date(nominalEnd.millis().min(nextYearStart.millis()));
}

function getPreviousEightDayStart(targetDate) {
  var date = ee.Date(targetDate);
  var yearStart = ee.Date.fromYMD(date.get('year'), 1, 1);
  return ee.Date(
    ee.Algorithms.If(
      date.millis().eq(yearStart.millis()),
      yearStart.advance(-1, 'year').advance(360, 'day'),
      date.advance(-8, 'day')
    )
  );
}

function getSolarZenithAngle(date, geometry) {
  var centid = date.getRelative('day', 'year');
  var lat = ee.Image.pixelLonLat()
    .select('latitude')
    .multiply(Math.PI / 180);
  var gamma = ee.Image(2).multiply(Math.PI).multiply(ee.Number(centid).add(284)).divide(365).sin();
  var decl = ee
    .Image(23.45)
    .multiply(Math.PI / 180)
    .multiply(gamma);
  var cosSZA = lat.sin().multiply(decl.sin()).add(lat.cos().multiply(decl.cos()));
  return cosSZA
    .clamp(-1, 1)
    .acos()
    .multiply(180 / Math.PI);
}

function getClimatologyImage(doy) {
  var climKeyDoy = ee.Number(doy).subtract(1).divide(8).floor().multiply(8).add(1);
  var imageId = ee.String('VIIRS_Climatology_DOY_').cat(climKeyDoy.format('%03d'));
  var col = CLIMATOLOGY_COL.filter(ee.Filter.eq('system:index', imageId));
  return ee.Image(
    ee.Algorithms.If(
      col.size().gt(0),
      col.first().select(['EVI2_idx', 'NDWI_idx']),
      ee.Image.constant([0, 0]).rename(['EVI2_idx', 'NDWI_idx']).updateMask(ee.Image(0))
    )
  );
}

function calcViirsIndicesAndQC(img, climImg) {
  img = ee.Image(img);
  climImg = ee.Image(climImg);
  // VIIRS reflectance is already scaled in Earth Engine.
  var nir = img.select('SurfReflect_I2').toFloat();
  var red = img.select('SurfReflect_I1').toFloat();
  var swir = img.select('SurfReflect_I3').toFloat();
  var evi2 = nir
    .expression('2.5*(NIR-Red)/(NIR+2.4*Red+1.0)', { NIR: nir, Red: red })
    .rename('EVI2_idx');
  var ndwi = nir.subtract(swir).divide(nir.add(swir)).rename('NDWI_idx');
  var validMask = evi2.gte(-1).and(evi2.lte(1)).and(ndwi.gte(-1)).and(ndwi.lte(1));
  return evi2.addBands(ndwi).updateMask(validMask);
}

function processERA5(start, end) {
  start = ee.Date(start);
  end = ee.Date(end);
  var eraFiltered = ERA5.filterDate(start, end);
  var bandNames = [
    'SR_Wm2',
    'VPD_kPa',
    'SM_0_28cm',
    'SM_0_100cm',
    'Tmax_K',
    'Tmin_K',
    'Precip_mm',
    'Precip_1mo',
    'Tskin_Day_K',
    'Tskin_Night_K'
  ];
  var emptyImage = ee.Image.constant(ee.List.repeat(0, bandNames.length))
    .rename(bandNames)
    .updateMask(ee.Image(0));
  return ee.Algorithms.If(
    eraFiltered.size().eq(0),
    emptyImage,
    (function () {
      var m = eraFiltered.mean();
      var sm1 = m.select('volumetric_soil_water_layer_1');
      var sm2 = m.select('volumetric_soil_water_layer_2');
      var sm3 = m.select('volumetric_soil_water_layer_3');
      var sm28 = m.expression('(7*L1+21*L2)/28', { L1: sm1, L2: sm2 }).rename('SM_0_28cm');
      var sm100 = m
        .expression('(7*L1+21*L2+72*L3)/100', { L1: sm1, L2: sm2, L3: sm3 })
        .rename('SM_0_100cm');
      var sr = m.select('surface_solar_radiation_downwards_sum').divide(86400).rename('SR_Wm2');
      // Use kelvins for temperature to match the LST inputs.
      var tMax = m.select('temperature_2m_max').rename('Tmax_K');
      var tMin = m.select('temperature_2m_min').rename('Tmin_K');
      // ERA5 skin temperature provides a bias-adjusted alternative for missing VIIRS day and night LST.
      var tskinDay = m.select('skin_temperature_max').rename('Tskin_Day_K');
      var tskinNight = m.select('skin_temperature_min').rename('Tskin_Night_K');
      // Convert to degrees Celsius only for the vapor pressure deficit calculation.
      var tempC = m.select('temperature_2m').subtract(273.15);
      var dewC = m.select('dewpoint_temperature_2m').subtract(273.15);
      var vpd = tempC
        .expression('0.6108*exp((17.27*T)/(T+237.3))', { T: tempC })
        .subtract(dewC.expression('0.6108*exp((17.27*T)/(T+237.3))', { T: dewC }))
        .max(0)
        .rename('VPD_kPa');
      var precip = eraFiltered
        .select('total_precipitation_sum')
        .sum()
        .multiply(1000)
        .rename('Precip_mm');
      var p1m = ERA5.filterDate(start.advance(-1, 'month'), start)
        .select('total_precipitation_sum')
        .sum()
        .multiply(1000)
        .rename('Precip_1mo');
      return sr
        .addBands(vpd)
        .addBands(sm28)
        .addBands(sm100)
        .addBands(tMax)
        .addBands(tMin)
        .addBands(precip)
        .addBands(p1m)
        .addBands(tskinDay)
        .addBands(tskinNight)
        .toFloat();
    })()
  );
}

function processLST(collection, start, end, outputName) {
  // Retain the original VIIRS LST units (K).
  var filtered = collection.filterDate(start, end);
  return ee.Algorithms.If(
    filtered.size().eq(0),
    ee.Image.constant(0).rename(outputName).updateMask(ee.Image(0)),
    filtered.mean().select('LST_1KM').rename(outputName)
  );
}

function buildIgbpOneHotImage(igbpImage) {
  igbpImage = ee.Image(igbpImage);
  var first = igbpImage.eq(IGBP_VALS[0]).rename(IGBP_ONE_HOT_BANDS[0]);
  var out = ee.Image(first);
  for (var i = 1; i < IGBP_VALS.length; i++) {
    out = out.addBands(igbpImage.eq(IGBP_VALS[i]).rename(IGBP_ONE_HOT_BANDS[i]));
  }
  return out.toFloat();
}

function exactIndices(date) {
  var col = VIIRS_REF_COL.filterDate(date, ee.Date(date).advance(1, 'day'));
  return ee
    .Image(
      ee.Algorithms.If(
        col.size().gt(0),
        calcViirsIndicesAndQC(
          ee
            .Image(col.first())
            .updateMask(WATER_MASK.unmask(0, false).eq(0))
            .updateMask(
              getSolarZenithAngle(date, null).lte(MAX_SOLAR_ZENITH).setDefaultProjection(GRID)
            ),
          ee.Image(0)
        ).select(['EVI2_idx', 'NDWI_idx']),
        ee.Image.constant([0, 0]).rename(['EVI2_idx', 'NDWI_idx']).updateMask(ee.Image(0))
      )
    )
    .setDefaultProjection(GRID);
}
function filledIndices(date) {
  date = ee.Date(date);
  var current = exactIndices(date),
    prev = exactIndices(getPreviousEightDayStart(date));
  var local = current
    .unmask(prev)
    .focal_mean({ radius: 5, kernelType: 'square', units: 'pixels', iterations: 1 });
  var clim = getClimatologyImage(date.getRelative('day', 'year').add(1));
  var climFill = clim.unmask(
    clim.setDefaultProjection(GRID).focal_mean({ radius: 5, kernelType: 'square', units: 'pixels' })
  );
  return current
    .unmask(prev, false)
    .unmask(local, false)
    .unmask(climFill, false)
    .unmask(0, false)
    .addBands(current.mask().reduce(ee.Reducer.min()).unmask(0, false).rename('SOURCE_ORIGINAL'));
}
function annualSurface(date) {
  var lcCol = ee.ImageCollection('MODIS/061/MCD12Q1');
  var year = ee
    .Number(date.get('year'))
    .min(ee.Date(lcCol.aggregate_max('system:time_start')).get('year'));
  // A valid annual class takes precedence over the preceding year, including water.
  var cover = lcCol
    .filter(ee.Filter.calendarRange(year.subtract(1), year, 'year'))
    .sort('system:time_start')
    .map(function (im) {
      var code = im.select('LC_Type1');
      return code
        .addBands(
          code
            .multiply(0)
            .toInt16()
            .add(ee.Date(im.get('system:time_start')).get('year'))
            .toInt16()
            .rename('LC_YEAR')
        )
        .updateMask(code.gte(1).and(code.lte(17)));
    })
    .mosaic()
    .setDefaultProjection(GRID);
  var lc = cover.select('LC_Type1').rename('Pixel_IGBP');
  var land = lc
    .gte(1)
    .and(lc.lte(16))
    .and(WATER_MASK.unmask(0, false).eq(0))
    .setDefaultProjection(GRID);
  var oneHot = buildIgbpOneHotImage(lc);
  var main = lc
    .remap(
      IGBP_VALS,
      IGBP_VALS.map(function () {
        return 1;
      }),
      0
    )
    .eq(1);
  return {lc:lc, land:land, oneHot:oneHot, cover:cover, main:main};
}

function inputImage(date) {
  date = ee.Date(date);
  var end = getEightDayEndExclusive(date),
    prevDate = getPreviousEightDayStart(date);
  var current = filledIndices(date),
    previous = filledIndices(prevDate);
  var delta = current.select('EVI2_idx').subtract(previous.select('EVI2_idx')).rename(EVI2_DELTA_BAND);
  var era = ee
    .Image(processERA5(date, end))
    .select([
      'SR_Wm2',
      'VPD_kPa',
      'Precip_mm',
      'Precip_1mo',
      'SM_0_100cm',
      'Tskin_Day_K',
      'Tskin_Night_K'
    ]);
  var eraValid = era
    .select(['SR_Wm2', 'VPD_kPa', 'Precip_mm', 'Precip_1mo', 'SM_0_100cm'])
    .mask()
    .reduce(ee.Reducer.min())
    .unmask(0, false);
  era = era.setDefaultProjection(ERA5.first().projection());
  era = era.unmask(era.focal_mean({ radius: 5, kernelType: 'circle', units: 'pixels', iterations: 5 }));
  var day = ee.Image(processLST(LST_DAY, date, end, 'LST_Day_K')),
    night = ee.Image(processLST(LST_NIGHT, date, end, 'LST_Night_K'));
  var lstValid = day.mask().and(night.mask()).unmask(0, false),
    fit = ee.Image(ASSET.lstFit);
  day = day.unmask(
    era.select('Tskin_Day_K').multiply(fit.select('slope_day')).add(fit.select('intercept_day'))
  );
  night = night.unmask(
    era.select('Tskin_Night_K').multiply(fit.select('slope_night')).add(fit.select('intercept_night'))
  );
  var soil = ee.Image(ASSET.mappingSoil), base = annualSurface(date);
  var lc=base.lc, land=base.land, cover=base.cover, oneHot=base.oneHot, main=base.main;
  var image = current
    .select(['EVI2_idx', 'NDWI_idx'])
    .addBands(delta)
    .addBands(era)
    .addBands(day)
    .addBands(night)
    .addBands(soil.select(['SOC_30cm', 'Nitrogen_30cm', 'Texture_30cm']))
    .addBands(ee.Image('USGS/GMTED2010_FULL').select('mea').rename('ELEV_m'))
    .addBands(oneHot)
    .addBands(lc)
    .addBands(cover.select('LC_YEAR'))
    .setDefaultProjection(GRID)
    .updateMask(land);
  var direct = current.select('SOURCE_ORIGINAL').and(previous.select('SOURCE_ORIGINAL'));
  var illumination = getSolarZenithAngle(date, null)
    .lte(MAX_SOLAR_ZENITH)
    .setDefaultProjection(GRID);
  var light = illumination.updateMask(land);
  // Table 2. Bits 0–3 describe original inputs before gap filling.
  // Bit 4 describes illumination and bit 5 describes land, independently of prediction.
  var qc = direct
    .unmask(0, false)
    .toUint8()
    .add(lstValid.toUint8().leftShift(1))
    .add(soil.select('QC_SOIL_VALID').unmask(0, false).eq(1).toUint8().leftShift(2))
    .add(eraValid.toUint8().leftShift(3))
    .add(illumination.unmask(0, false).toUint8().leftShift(4))
    .add(land.unmask(0, false).toUint8().leftShift(5));
  var p1 = ERA5.filterDate(date.advance(-1, 'month'), date).select('total_precipitation_sum').sum();
  var sources = ee.Image.cat([
    current.select('SOURCE_ORIGINAL').rename('QC_VIIRS_REAL'),
    direct.rename('QC_EVI2_DELTA_DIRECT'),
    lstValid.rename('QC_LST_VALID'),
    eraValid.rename('QC_ERA5_VALID'),
    p1.mask().unmask(0, false).rename('QC_P1_ORIGINAL'),
    soil.select(['QC_SOIL_VALID', 'SOIL_HAS_DATA']),
    land.rename('QC_LAND'),
    light.rename('QC_LIGHT_VALID'),
    main.rename('QC_IGBP_TRAINED')
  ])
    .unmask(0, false)
    .toUint8();
  return image
    .addBands(sources)
    .addBands(light.rename('LIGHT_VALID'))
    .addBands(main.rename('ROUTE_MAIN'))
    .updateMask(land)
    .addBands(qc.unmask(0, false).toUint8().rename('QC_BASE'));
}

// =============================================================================
// Pin network parameters and feature calculation
// =============================================================================

function loadSpecs(purpose) {
  var rows = ee
      .FeatureCollection(parameterTable(purpose))
      .filter(ee.Filter.eq('fit_purpose', purpose))
      .getInfo().features,
    specs = {};
  rows.forEach(function (row) {
    var s = JSON.parse(row.properties.spec_json),
      n = s.route === 'Main' ? 17 : 4;

    check(s.training_sensor === 'Suomi-NPP', 'Unexpected training sensor');
    check(
      s.pin_outer_folds === 5 && s.fit_purpose === purpose,
      'Expected stage-specific PIN parameters after local five-fold fitting.'
    );
    var expected = EXPECTED_FITS[purpose];
    check(s.workflow === STEP_TAG && s.tower_field === 'IGBP_code_used' &&
      s.schedule_rule === 'internal_site_pilot_full_replay' &&
      s.fitted_rows === expected[0] && s.fit_records_sha256 === expected[1] &&
      s.fit_sites_sha256 === expected[2], 'Incompatible Pin weights or training membership.');
    if (purpose === 'record_split') check(s.record_seed === EXPERIMENT_SEED, 'Unexpected RRP seed.');

    if (s.param_names.length !== 11 || s.static_inputs.length !== n || s.layers[2].weight.length !== 11)
      throw new Error('Invalid PIN architecture. Expected 17 or 4 inputs and layers of 16, 8 and 11.');
    if (
      s.route === 'Fallback' &&
      s.static_inputs.some(function (v) {
        return /^IGBP|PFT/.test(v);
      })
    )
      throw new Error('Fallback must exclude plant functional types.');
    var expectedStatic = ['SOC_30cm', 'Nitrogen_30cm', 'Texture_30cm', 'ELEV_m'].concat(
      s.route === 'Main' ? IGBP_ONE_HOT_BANDS : []
    );
    if (JSON.stringify(s.static_inputs) !== JSON.stringify(expectedStatic))
      throw new Error('Incorrect static input order.');
    var low = [0.3, 0.005, 0, 5, 5, 0.3, 0.5, 0.025, 1, -1, -1],
      high = [6, 0.15, 40, 35, 35, 5, 4, 0.975, 6, 1, 1];
    low.forEach(function (v, i) {
      if (Math.abs(s.param_lower[i] - v) > 1e-6 || Math.abs(s.param_upper[i] - high[i]) > 1e-6)
        throw new Error('Incorrect PIN parameter bounds.');
    });
    var widths = [n, 16, 8, 11];
    s.layers.forEach(function (l, i) {
      if (
        l.weight.length !== widths[i + 1] ||
        l.bias.length !== widths[i + 1] ||
        l.weight.some(function (r) {
          return r.length !== widths[i];
        })
      )
        throw new Error('PIN matrix dimensions do not match.');
    });
    if (s.fit_purpose !== purpose || s.deployment_rule !== 'dataset_specific_final_refit')
      throw new Error('Incorrect training population or deployment rule.');
    if (!s.fit_records_sha256 || !s.fit_sites_sha256)
      throw new Error('Missing training record or site digest.');
    if (specs[s.route])
      throw new Error('Expected one final network per training population and route.');
    specs[s.route] = s;
  });
  if (!specs.Main || !specs.Fallback) throw new Error('Missing Main or Fallback network parameters.');
  return specs;
}
function pinParameters(input, spec, isImage) {
  var C = isImage
    ? function (v) {
        return ee.Image(v);
      }
    : function (v) {
        return ee.Number(v);
      };
  var get = isImage
    ? function (n) {
        return input.select(n);
      }
    : function (n) {
        return ee.Number(input.get(n));
      };
  var sigmoid = function (v) {
    return C(1).divide(v.multiply(-1).exp().add(1));
  };
  var xs = spec.static_inputs.map(function (n, i) {
    var v = get(n);
    if (i < 2) v = v.max(0).add(1).log();
    return v.subtract(spec.scaler.smean[i]).divide(spec.scaler.sstd[i]);
  });
  var a = isImage
    ? ee.Image.cat(xs).toArray().toArray(1)
    : ee.Array(ee.List(xs)).reshape([xs.length, 1]);
  spec.layers.forEach(function (l, i) {
    a = isImage
      ? ee.Image.constant(ee.Array(l.weight))
          .matrixMultiply(a)
          .add(ee.Image.constant(ee.Array(l.bias).reshape([l.bias.length, 1])))
      : ee
          .Array(l.weight)
          .matrixMultiply(a)
          .add(ee.Array(l.bias).reshape([l.bias.length, 1]));
    if (i < 2) a = a.max(0);
    if (isImage) a = a.setDefaultProjection(GRID);
  });
  return spec.param_names.map(function (_, i) {
    var z = isImage ? a.arrayGet([i, 0]) : a.get([i, 0]);
    return sigmoid(z)
      .multiply(spec.param_upper[i] - spec.param_lower[i])
      .add(spec.param_lower[i]);
  });
}

function pinForward(input, spec, isImage, grid) {
  var C = isImage
    ? function (v) {
        return ee.Image(v);
      }
    : function (v) {
        return ee.Number(v);
      };
  var get = isImage
    ? function (n) {
        return input.select(n);
      }
    : function (n) {
        return ee.Number(input.get(n));
      };
  var sigmoid = function (v) {
    return C(1).divide(v.multiply(-1).exp().add(1));
  };
  var p = grid && isImage ? spec.param_names.map(function (name) {
    return grid.image.select(name);
  }) : pinParameters(input, spec, isImage);
  var qe = get('EVI2_delta_1period').divide(spec.scaler.delta_std).max(-20).min(20).multiply(2).exp();
  var q = qe.subtract(1).divide(qe.add(1)),
    shift = p[9].multiply(q.max(0)).add(p[10].multiply(q.multiply(-1).max(0)));
  var ratio = p[0]
    .subtract(0.3)
    .divide(5.7)
    .max(1e-6)
    .min(1 - 1e-6);
  var keff = sigmoid(ratio.divide(C(1).subtract(ratio)).log().add(shift))
    .multiply(5.7)
    .add(0.3);
  var temperature = get('LST_Day_K').add(get('LST_Night_K')).divide(2).subtract(273.15);
  var sigma = isImage
    ? p[4].where(temperature.lt(p[2]), p[3])
    : ee.Number(ee.Algorithms.If(temperature.lt(p[2]), p[3], p[4]));
  var ft = temperature.subtract(p[2]).divide(sigma).pow(2).multiply(-0.5).exp();
  var fd = sigmoid(get('VPD_kPa').max(1e-4).divide(p[5]).log().multiply(p[6]).multiply(-1));
  var u = get('NDWI_idx').max(-1).min(1).add(1).divide(2).max(1e-4);
  var fn = sigmoid(u.divide(p[7]).log().multiply(p[8]));
  var light = C(1)
    .subtract(keff.multiply(get('EVI2_idx').max(0).min(1)).multiply(-1).exp())
    .multiply(get('SR_Wm2').max(0));
  var eff = p[1].multiply(ft).multiply(fd).multiply(fn);
  return [light, eff, light.multiply(eff)];
}
function attachPin(f, spec) {
  var z = pinForward(f, spec, false),
    p = 'Pin' + spec.route;
  return f
    .set(p + '_light', z[0])
    .set(p + '_eff', z[1])
    .set(p + '_product', z[2]);
}
function pinImage(im, spec, grid) {
  var z = pinForward(im, spec, true, grid),
    p = 'Pin' + spec.route;
  return im.addBands(ee.Image.cat(z).rename([p + '_light', p + '_eff', p + '_product']));
}
function cacheFeatures(purpose) {
  var specs = loadSpecs(purpose), rows = stageRows(purpose);

  return rows.map(function (f) {
    return attachPin(attachPin(f, specs.Main), specs.Fallback)
      .set('pin_version', VERSION)
      .set('pin_fit_purpose', purpose)
      .set('pin_fit_records_sha256', specs.Main.fit_records_sha256);
  });
}

// =============================================================================
// Fitting populations and ensemble weights
// =============================================================================

function purposeOf(n, y) {
  if (n === 6) check(y >= 2013 && y <= 2025 && y % 1 === 0, 'Invalid temporal boundary');
  return {
    4: 'record_split',
    5: 'development',
    6: 'temporal_' + y,
    7: 'independent_test',
    8: 'production'
  }[n];
}

function stageName(n, y) {
  return 'S' + n + (n === 6 ? '_' + y : '');
}

function stageParams(pool, route) {
  check(
    pool.purpose === purposeOf(pool.stage, pool.year) && ROUTES.indexOf(route) >= 0,
    'Unknown fitting population or route'
  );

  return MODEL_PARAMS;
}

function openStage(n, y) {
  var purpose = purposeOf(n, y);
  verifySources();
  if (n === 5 || n === 7) { requireAsset(ASSET.reserved); auditReserved(); }
  requireAsset(parameterTable(purpose));
  // The table stores the three Pin features for each configuration.
  if (
    !saveTable(cacheId(purpose), function () {
      return cacheFeatures(purpose);
    })
  )
    return null;
  var rows = table(cacheId(purpose));
  return {
    stage: n,
    year: y,
    purpose: purpose,
    specs: loadSpecs(purpose),
    main: rows.filter(ee.Filter.eq('Model_Route', 'Main')),
    fallback: rows.filter(ee.Filter.eq('Model_Route', 'Fallback'))
  };
}
function splitForWeights(stage, train, evalRows, reserved) {
  return {
    stage: stage.stage,
    year: stage.year,
    purpose: stage.purpose,
    tag: stageName(stage.stage, stage.year),
    train: train,
    evaluation: evalRows,
    reserved: reserved || ee.FeatureCollection([]),
    fit: train.filter(ee.Filter.eq('weight_holdout', 0)),
    cal: train.filter(ee.Filter.eq('weight_holdout', 1))
  };
}
function prepareEnsemble(pool, specs) {
  assertSupport(pool, specs);

  var ready = ROUTES.map(function (route) {
    return checkpointRoute(pool, route);
  });
  return ready[0] && ready[1];
}

function assertSupport(pool, specs) {
  var cache = table(cacheId(pool.purpose));
  var size = ee
    .Dictionary({
      expected: (pool.stage === 5 || pool.stage === 7) ? table(ASSET.reserved).size().add(106008) : 106008,
      count: cache.size(),
      unique: cache.aggregate_count_distinct('_source_feature_id')
    })
    .getInfo();
  check(
    size.expected === size.count && size.unique === size.count,
    'The feature table contains missing or duplicate records.'
  );

  var info = ee
    .Dictionary({
      fits: pool.train.size(),
      cal: pool.cal.size(),
      inner: pool.fit.size(),
      eval: pool.evaluation.size(),
      nSites: pool.train.aggregate_count_distinct('site_id'),
      cacheDigest: pool.train.aggregate_first('pin_fit_records_sha256'),
      version: pool.train.aggregate_first('pin_version'),
      purpose: pool.train.aggregate_first('pin_fit_purpose')
    })
    .getInfo();

  if (pool.stage === 4) check(info.fits === 84859 && info.eval === 21149, 'Incorrect record count for the random partition.');
  if (pool.stage === 5) check(info.eval === 12400, 'Incorrect validation record count.');
  if (pool.stage === 7) check(info.eval === 12191, 'Incorrect independent test record count.');

  ROUTES.forEach(function (r) {
    check(
      specs[r].fitted_rows === info.fits &&
        specs[r].fit_records_sha256 === info.cacheDigest &&
        info.purpose === pool.purpose &&
        info.version === VERSION,
      'Inconsistent Pin training population for ' + r
    );
  });
  check(
    info.inner > 0 &&
      info.cal >= 3 &&
      info.inner + info.cal === info.fits &&
      (pool.stage === 8 || info.eval > 0),
    'Invalid fitting or evaluation sample size.'
  );
  pool.n = info.fits;
  pool.digest = info.cacheDigest;

}

function makeSvmBandNames(inputBands) {
  return inputBands.map(function (b) {
    return b + '_svm';
  });
}

function computeStats(col, inputBands) {
  inputBands = inputBands || INPUT_BANDS_MAIN;
  return col.reduceColumns({ reducer: ee.Reducer.minMax().forEach(inputBands), selectors: inputBands });
}

function addSvmNormBands(fc, stats, inputBands) {
  inputBands = inputBands || INPUT_BANDS_MAIN;
  var statsDict = ee.Dictionary(stats);
  return fc.map(function (f) {
    var dict = {};
    for (var i = 0; i < inputBands.length; i++) {
      var b = inputBands[i],
        mn = ee.Number(statsDict.get(b + '_min')),
        mx = ee.Number(statsDict.get(b + '_max'));
      dict[b + '_svm'] = ee.Number(f.get(b)).subtract(mn).divide(mx.subtract(mn).max(1e-6)).clamp(0, 1);
    }
    return f.set(dict);
  });
}

function learnTransferWeights(calib) {
  var columns = getRawPredictionColNames();
  var valid = calib.filter(ee.Filter.notNull([OUTPUT_BAND].concat(columns))).map(function (f) {
    var out = f;
    columns.forEach(function (c) {
      out = out.set(
        '_error2_' + c,
        ee
          .Number(f.get(OUTPUT_BAND))
          .subtract(ee.Number(f.get(c)))
          .pow(2)
      );
    });
    return out;
  });
  var per = ee.Reducer.linearFit()
    .combine(ee.Reducer.pearsonsCorrelation(), '', true)
    .combine(ee.Reducer.mean(), '', false);
  var reducer = per.forEach(columns).combine(ee.Reducer.count(), 'n_', false),
    selectors = [];
  columns.forEach(function (c) {
    selectors = selectors.concat([OUTPUT_BAND, c, '_error2_' + c]);
  });
  selectors.push(OUTPUT_BAND);
  var stats = ee.Dictionary(valid.reduceColumns(reducer, selectors));
  var scores = columns.map(function (c) {
    var corr = stats.get(c + '_correlation'),
      slope = stats.get(c + '_scale');
    var r2 = ee
      .Number(ee.Algorithms.If(corr, corr, 0))
      .pow(2)
      .max(0);
    slope = ee.Number(ee.Algorithms.If(ee.Algorithms.IsEqual(slope, null), 0, slope));
    var mse = stats.get(c + '_mean');
    mse = ee.Number(ee.Algorithms.If(ee.Algorithms.IsEqual(mse, null), 0, mse));
    return r2
      .multiply(ee.Number(1).subtract(slope.subtract(1).abs()).max(0))
      .divide(mse.sqrt().max(1e-6));
  });
  var total = ee.Number(ee.List(scores).reduce(ee.Reducer.sum()));
  return ee.List(
    ee.Algorithms.If(
      ee.Number(stats.get('n_count')).gte(3).and(total.gt(0)),
      scores.map(function (score) {
        return ee.Number(score).divide(total.max(1e-12));
      }),
      columns.map(function (_, i) {
        return i === 0 ? 1 : 0;
      })
    )
  );
}

// =============================================================================
// Main and Fallback estimation heads
// =============================================================================

function trainNative(train, bands, params) {
  var clean = train.select({ propertySelectors: bands.concat([OUTPUT_BAND]), retainGeometry: false });
  var stats = computeStats(clean, bands),
    svm = addSvmNormBands(clean, stats, bands);

  var fitters = {
    RF: function () {
      return ee.Classifier.smileRandomForest(params.RF);
    },
    GBDT: function () {
      return ee.Classifier.smileGradientTreeBoost(params.GBDT);
    },
    SVM: function () {
      return ee.Classifier.libsvm(params.SVM);
    }
  };
  return {
    stats: stats,
    models: MEMBERS.map(function (k) {
      var scaled = k === 'SVM';
      return fitters[k]()
        .setOutputMode('REGRESSION')
        .train({
          features: scaled ? svm : clean,
          classProperty: OUTPUT_BAND,
          inputProperties: scaled ? makeSvmBandNames(bands) : bands
        });
    })
  };
}

function getRawPredictionColNames() {
  return ['p_0', 'p_1', 'p_2'];
}

function summarizeRows(rows, weights) {
  return rows.map(function (f) {
    var p = ee.List([f.get('p_0'), f.get('p_1'), f.get('p_2')]);
    var mean = ee.Number(0);
    [0, 1, 2].forEach(function (i) {
      mean = mean.add(ee.Number(p.get(i)).multiply(ee.Number(weights.get(i))));
    });
    return f
      .set('Pred_Ensemble', mean.max(0))
      .set('Spread', p.reduce(ee.Reducer.stdDev()))
      .set('weight_RF', weights.get(0))
      .set('weight_GBDT', weights.get(1))
      .set('weight_SVR', weights.get(2));
  });
}

function baseId(pool, route, kind) {
  return indexFolder + pool.tag + '_' + route + '_' + kind;
}

function rfId(pool, route, inner) {
  return indexFolder + pool.tag + '_' + route + (inner ? '_innerRF' : '_fullRF');
}
function ensureRF(pool, route, inner) {
  var fit = inner ? pool.fit : pool.train,
    id = rfId(pool, route, inner),
    bands = bandsFor(route);
  if (exists(id)) return true;
  if (!room() || activeDescriptions()[jobName(id)]) return false;

  var rf = trainNative(fit, bands, stageParams(pool, route)).models[0];
  Export.classifier.toAsset({ classifier: rf, assetId: id, description: jobName(id) });
  submitted++;
  return false;
}
function memberBundle(pool, route, inner) {
  var bands = bandsFor(route),
    train = inner ? pool.fit : pool.train;
  var bundle = trainNative(train, bands, stageParams(pool, route)),
    id = rfId(pool, route, inner);

  requireAsset(id);
  bundle.models[0] = ee.Classifier.load(id);
  bundle.loadedForest = true;
  return bundle;
}
function predictForestRows(fc, forest, bands) {
  // Unique grid cells represent individual records when applying the saved forest.

  var dx = 1 / 1024,
    proj = ee.Projection('EPSG:4326', [dx, 0, 0, 0, -dx, 0]);
  var indexed = fc.map(function (f) {
    // The two source tables occupy disjoint sets of cells.
    var n = ee.Number.parse(ee.String(f.get('_source_feature_id')).slice(-6), 16)
      .add(ee.Number(ee.Algorithms.If(ee.Algorithms.IsEqual(f.get('Model_Route'), 'Fallback'), 262144, 0)));
    var xy = f.geometry().coordinates();
    var loc = ee.Geometry.Point([
      n.mod(512).add(0.5).multiply(dx),
      n.divide(512).floor().add(0.5).multiply(-dx)
    ]);
    return f.setGeometry(loc).set('_rfX', xy.get(0)).set('_rfY', xy.get(1));
  });
  var features = indexed
    .reduceToImage(bands, ee.Reducer.first().forEach(bands))
    .rename(bands)
    .toDouble()
    .setDefaultProjection(proj);
  var raster = features.classify(forest).rename('p_0');
  var fields = KEY_FIELDS.concat(bands);
  return raster
    .sampleRegions({
      collection: indexed,
      properties: fields.concat(['_rfX', '_rfY']),
      projection: proj,
      tileScale: 2,
      geometries: false
    })
    .map(function (f) {
      return ee
        .Feature(f.setGeometry(ee.Geometry.Point([f.get('_rfX'), f.get('_rfY')])))
        .select(fields.concat(['p_0']));
    });
}
function compactPredict(fc, bundle, bands) {
  var thin = fc.select(KEY_FIELDS.concat(bands));
  var rf = bundle.loadedForest
    ? predictForestRows(thin, bundle.models[0], bands)
    : thin.classify(bundle.models[0], 'p_0');
  var tree = rf.classify(bundle.models[1], 'p_1');
  var scaled = addSvmNormBands(tree, bundle.stats, bands).select(
    KEY_FIELDS.concat(['p_0', 'p_1'], makeSvmBandNames(bands))
  );
  return scaled.classify(bundle.models[2], 'p_2').select(KEY_FIELDS.concat(['p_0', 'p_1', 'p_2']));
}
function checkpointWeights(pool, route) {
  var cal = table(baseId(pool, route, 'calibration'));
  var valid = cal.filter(ee.Filter.notNull([OUTPUT_BAND, 'p_0', 'p_1', 'p_2']));
  var counts = ee
    .Dictionary({ expected: pool.cal.size(), actual: cal.size(), complete: valid.size() })
    .getInfo();
  check(
    counts.expected >= 3 && counts.expected === counts.actual && counts.complete === counts.actual,
    'Incomplete member predictions in ' + pool.tag + ' ' + route + ' calibration'
  );
  return learnTransferWeights(cal);
}
function checkpointRoute(pool, route) {
  var cal = baseId(pool, route, 'calibration'),
    out = baseId(pool, route, 'predictions'),
    bands = bandsFor(route);
  if (pool.stage !== 8 && exists(out) && exists(cal)) return true;
  var ready = true;
  if (!exists(cal)) {
    if (ensureRF(pool, route, true))
      saveTable(cal, function () {
        return compactPredict(pool.cal, memberBundle(pool, route, true), bands).map(function (f) {
          return f.set({
            version: VERSION,
            fit_purpose: pool.purpose,
            route: route,
            calibration_fit_n: pool.fit.size(),
            internal_calibration_n: pool.cal.size()
          });
        });
      });
    ready = false;
  }
  if (!ensureRF(pool, route, false)) ready = false;
  if (!ready) return false;
  if (pool.stage === 8) return true;
  return saveTable(out, function () {
    var bundle = memberBundle(pool, route, false),
      weights = checkpointWeights(pool, route);
    var evaluation = route === 'Fallback' ? pool.evaluation.merge(pool.reserved) : pool.evaluation;
    return summarizeRows(compactPredict(evaluation, bundle, bands), weights).map(function (f) {
      return f.set({
        test_stage: pool.tag,
        test_scope: 'TABLE_S2_STAGE_REFIT',
        full_head_fitting_n: pool.train.size(),

        fit_purpose: pool.purpose,
        method: 'PIN11_RF_GBDT_SVR',
        version: VERSION
      });
    });
  });
}

// =============================================================================
// CART comparison and calibration of ensemble spread
// =============================================================================

function cartValidation(pool) {
  var cart = ee.Classifier.smileCart(MODEL_PARAMS.CART)
    .setOutputMode('REGRESSION')
    .train({
      features: pool.train.select(INPUT_BANDS_MAIN.concat([OUTPUT_BAND])),
      classProperty: OUTPUT_BAND,
      inputProperties: INPUT_BANDS_MAIN
    });
  return pool.evaluation
    .select(KEY_FIELDS.concat(INPUT_BANDS_MAIN))
    .classify(cart, 'CART')
    .select(['row_key', 'CART']);
}
function joinValues(left, right, names, outer) {
  var pair = ee.Join.saveFirst({ matchKey: '_other', outer: !!outer }).apply(
    left,
    right,
    ee.Filter.equals({ leftField: 'row_key', rightField: 'row_key' })
  );
  return ee.FeatureCollection(pair).map(function (f) {
    var row = ee.Feature(f),
      extra = row.get('_other'),
      base = row.select(row.propertyNames().remove('_other').remove('system:index'));
    return ee.Feature(
      ee.Algorithms.If(
        ee.Algorithms.IsEqual(extra, null),
        base,
        base.copyProperties(ee.Feature(extra), names)
      )
    );
  });
}
function predictColumns(pool, r) {
  return table(baseId(pool, r, 'predictions')).map(function (f) {
    return f
      .set('RF', f.get('p_0'))
      .set('GBDT', f.get('p_1'))
      .set('SVR', f.get('p_2'))
      .set('system:time_start', ee.Date(f.get('Start_Date')).millis())
      .set('Date', f.get('Start_Date'))
      .set('time_millis', ee.Date(f.get('Start_Date')).millis());
  });
}
function scaledError(fc, pred, sd) {
  var errs = fc.map(function (f) {
    return f.set(
      'absError',
      ee
        .Number(f.get(pred))
        .subtract(ee.Number(f.get(OUTPUT_BAND)))
        .abs()
    );
  });
  var q = errs
    .reduceColumns(ee.Reducer.percentile({ percentiles: [80], outputNames: ['q80'], maxRaw: 100000 }), [
      'absError'
    ])
    .get('q80');
  var mu = ee.Number(ee.Algorithms.If(errs.size(), errs.aggregate_mean(sd), 0));
  return ee.Algorithms.If(mu.gt(0), ee.Number(q).divide(mu), null);
}

// Main uses one scale factor per IGBP class. Fallback uses one pooled factor.
// These factors apply to ensemble spread and leave the GPP estimate unchanged.

function fitCalibration(pool) {
  check(pool.stage === 5, 'Calibration requires the Step 5 validation records.');
  var m = predictColumns(pool, 'Main');
  var f = predictColumns(pool, 'Fallback').filter(ee.Filter.eq('Model_Route', 'Fallback'));
  var fit = ee.List(pool.train.aggregate_array('site_id')).distinct();
  var test = ee
    .List(
      table(cacheId(pool.purpose))
        .filter(ee.Filter.or(
          ee.Filter.and(ee.Filter.eq('Model_Route', 'Main'), ee.Filter.eq('Split_Group', GROUP.TEST)),
          ee.Filter.and(ee.Filter.eq('Model_Route', 'Fallback'), ee.Filter.eq('Split_Group', FB_GROUP.TEST))
        ))
        .aggregate_array('site_id')
    )
    .distinct();
  var main = ee.List(m.aggregate_array('site_id')).distinct();
  var fb = ee.List(f.aggregate_array('site_id')).distinct();
  var fields = [OUTPUT_BAND, 'Pred_Ensemble', 'Spread', 'site_id', 'Tower_IGBP'];
  var audit = ee
    .Dictionary({
      nMain: main.size(),
      safeMain: main.removeAll(fit).removeAll(test).size(),
      nFallback: fb.size(),
      safeFallback: fb.removeAll(fit).removeAll(test).removeAll(main).size(),
      reserved: pool.reserved.size(),
      valid: f.filter(ee.Filter.notNull(fields)).size(),
      unique: f.aggregate_count_distinct('row_key'),
      expected: pool.evaluation.size(),
      mainComplete: m.filter(ee.Filter.notNull(fields)).size(),
      mainUnique: m.aggregate_count_distinct('row_key')
    })
    .getInfo();
  check(
    audit.nMain === audit.safeMain && audit.nFallback === audit.safeFallback,
    'Overlapping calibration sites.'
  );
  check(
    audit.expected === audit.mainComplete &&
      audit.expected === audit.mainUnique &&
      audit.reserved === audit.valid &&
      audit.reserved === audit.unique,
    'Incomplete calibration predictions.'
  );

  function group(rows, route, k, nFit) {
    return summaryRecord({
      route: route,
      code: k,
      n: rows.size(),
      n_fit: nFit,
      sites: rows.aggregate_count_distinct('site_id'),
      alpha: scaledError(rows, 'Pred_Ensemble', 'Spread'),
      version: VERSION,
      workflow: STEP_TAG
    });
  }
  var factors = IGBP_VALS.map(function (k) {
    return group(
      m.filter(ee.Filter.eq('Tower_IGBP', k)),
      'Main',
      k,
      pool.train.filter(ee.Filter.eq('Tower_IGBP', k)).size()
    );
  });
  factors.push(group(f, 'Fallback', 0, pool.train.size()));
  return ee.FeatureCollection(factors);
}
function calibrationId() {
  return indexFolder + 'S5_alpha';
}
function decodeCalibration(rows) {
  var seen = {},
    alpha = {},
    unsupported = [],
    absentInFit = [],
    fallback = null;
  check(rows.length === IGBP_VALS.length + 1, 'Incomplete Step 5 factors.');
  rows.forEach(function (row) {
    var r = row.properties,
      k = r.code;
    check(r.version === VERSION && r.workflow === STEP_TAG && !seen[k], 'Inconsistent or duplicate uncertainty factor.');
    check(
      (k === 0 && r.route === 'Fallback') || (IGBP_VALS.indexOf(k) >= 0 && r.route === 'Main'),
      'Incorrect class or route.'
    );
    seen[k] = true;
    if (k !== 0 && !r.n_fit) absentInFit.push(k);
    if (!r.n || typeof r.alpha !== 'number' || !isFinite(r.alpha) || r.alpha < 0) {
      unsupported.push(k);
      return;
    }
    if (k === 0) fallback = r.alpha;
    else alpha[k] = r.alpha;
  });

  return { alpha: alpha, fallback: fallback, unsupported: unsupported, absentInFit: absentInFit };
}
function loadCalibration() {
  return decodeCalibration(table(calibrationId()).getInfo().features);
}
function applyCalibration(fc, cal) {
  return fc.map(function (f) {
    var k = ee.Number(f.get('Tower_IGBP')).format('%d');
    var main = ee.Algorithms.IsEqual(f.get('Model_Route'), 'Main');
    var a = ee.Number(
      ee.Algorithms.If(
        main,
        ee.Dictionary(cal.alpha).get(k, -1),
        cal.fallback === null ? -1 : cal.fallback
      )
    );
    return f
      .set('PinFlux', f.get('Pred_Ensemble'))
      .set('fallback_bias_correction', 'not_applied')
      .set(
        'Uncertainty_Calibrated',
        ee.Algorithms.If(a.gte(0), ee.Number(f.get('Spread')).multiply(a), null)
      );
  });
}

// =============================================================================
// Evaluation metrics and reference products
// =============================================================================

function estimateMetrics(fc, label, band) {
  var vals = fc.filter(ee.Filter.notNull([OUTPUT_BAND, band])).map(function (f) {
    var e = ee.Number(f.get(band)).subtract(ee.Number(f.get(OUTPUT_BAND)));
    return f.set({ _se: e.pow(2), _ae: e.abs(), _err: e });
  });
  var stats = vals.reduceColumns(
    ee.Reducer.pearsonsCorrelation().combine(ee.Reducer.linearFit(), '', true),
    [OUTPUT_BAND, band]
  );
  var r = stats.get('correlation'),
    n = vals.size();
  return summaryRecord({
    Model_Name: label,
    n: n,
    sites: vals.aggregate_count_distinct('site_id'),
    R2: ee.Algorithms.If(ee.Algorithms.IsEqual(r, null), null, ee.Number(r).pow(2)),
    RMSE: ee.Algorithms.If(n, ee.Number(vals.aggregate_mean('_se')).sqrt(), null),
    MAE: vals.aggregate_mean('_ae'),
    Bias: vals.aggregate_mean('_err'),
    Slope: stats.get('scale'),
    Pred_Mean: vals.aggregate_mean(band),
    units: 'g C m-2 d-1',
    version: VERSION
  });
}

// Comparisons use exact composite dates and average daily rates.
function addReferences(rows) {
  var mod = ee.ImageCollection('MODIS/061/MOD17A2HGF');
  var times = ee.List(rows.aggregate_array('Start_Date')).distinct();
  var result = ee
    .FeatureCollection(
      times.map(function (t) {
        var start = ee.Date(t),
          days = getEightDayEndExclusive(start).difference(start, 'day');
        var col = mod.filterDate(start, start.advance(1, 'day')).select(['Gpp', 'Psn_QC']);
        var image = ee.Image(
          ee.Algorithms.If(
            col.size(),
            col.first(),
            ee.Image.constant([-9999, -9999]).rename(['Gpp', 'Psn_QC'])
          )
        );
        var img = image.select('Gpp');
        var gpp = img
          .updateMask(img.gte(0).and(img.lte(30000)))
          .multiply(0.1)
          .divide(days)
          .rename('MOD17_GPP');
        return gpp
          .addBands(image.select('Psn_QC').rename('MODIS_QC'))
          .toDouble()
          .unmask(-9999, false)
          .sampleRegions({
            collection: rows.filter(ee.Filter.eq('Start_Date', t)),
            projection: GRID,
            tileScale: 8,
            geometries: true
          });
      })
    )
    .flatten();
  if (REFERENCE_TABLE) {
    var reference = table(REFERENCE_TABLE).filter(ee.Filter.notNull(['row_key', 'VNP17_GPP']));
    check(
      reference.size().getInfo() === reference.aggregate_count_distinct('row_key').getInfo(),
      'Duplicate VNP17 reference keys'
    );
    result = joinValues(result, reference, ['VNP17_GPP'], true);
  }
  return result.map(function (f) {
    return f.set('MODIS_GPP', f.get('MOD17_GPP'));
  });
}
function stepResults(pool) {
  var n = pool.stage,
    base = indexFolder + pool.tag + (pool.stage === 7 && REFERENCE_TABLE ? '_VNP17' : ''),
    main = predictColumns(pool, 'Main'),
    other = predictColumns(pool, 'Fallback');
  var fOnMain = other.filter(ee.Filter.eq('Model_Route', 'Main')).map(function (f) {
    return f.set('Fallback_on_main', f.get('Pred_Ensemble')).set('Fallback_spread', f.get('Spread'));
  });
  if (n === 5) {
    main = joinValues(main, table(base + '_CART'), ['CART'], false);
  }

  var detail = base + '_details',
    report = base + '_metrics';
  if (
    !saveTable(detail, function () {
      var paired = joinValues(main, fOnMain, ['Fallback_on_main', 'Fallback_spread'], false);
      if (n === 5 || n === 7) {
        var reserved = other.filter(ee.Filter.eq('Model_Route', 'Fallback'));
        var calibrated = applyCalibration(paired.merge(reserved), loadCalibration());
        if (n === 7) return addReferences(calibrated);
        return calibrated;
      }
      return paired.map(function (f) {
        return f.set('PinFlux', f.get('Pred_Ensemble'));
      });
    })
  )
    return;
  var rows = table(detail),
    mainRows = rows.filter(ee.Filter.eq('Model_Route', 'Main'));
  var support = ee
    .Dictionary({
      expected: pool.evaluation.size().add(pool.reserved.size()),
      rows: rows.size(),
      valid: rows
        .filter(ee.Filter.notNull(['row_key', OUTPUT_BAND, 'RF', 'GBDT', 'SVR', 'PinFlux']))
        .size(),
      unique: rows.aggregate_count_distinct('row_key')
    })
    .getInfo();
  check(
    support.rows === support.expected &&
      support.valid === support.expected &&
      support.unique === support.expected,
    'Missing or duplicated evaluation rows'
  );
  if (
    !saveTable(report, function () {
      var columns = ['RF', 'GBDT', 'SVR', 'PinFlux', 'Fallback_on_main'];
      if (n === 5) columns.push('CART');
      var metrics = columns.map(function (k) {
        return estimateMetrics(mainRows, pool.tag + '_main_domain_' + k, k);
      });
      if (n === 6) {
        for (var year = pool.year; year <= 2025; year++) {
          var yearly = mainRows
            .filter(ee.Filter.gte('Start_Date', year + '-01-01'))
            .filter(ee.Filter.lt('Start_Date', year + 1 + '-01-01'));
          metrics.push(
            estimateMetrics(yearly, pool.tag + '_year_' + year, 'PinFlux')
              .set('test_year', year)
              .set('split_year', pool.year)
          );
        }
      }
      if (n === 7) {
        metrics.push(
          estimateMetrics(
            rows.filter(ee.Filter.eq('Model_Route', 'Fallback')),
            'Independent_Fallback',
            'PinFlux'
          )
        );
        var common = mainRows.filter(ee.Filter.gte('MOD17_GPP', 0));
        if (REFERENCE_TABLE) common = common.filter(ee.Filter.gte('VNP17_GPP', 0));
        var keys = REFERENCE_TABLE ? ['MOD17_GPP', 'VNP17_GPP', 'PinFlux'] : ['MOD17_GPP', 'PinFlux'];
        keys.forEach(function (k) {
          metrics.push(
            estimateMetrics(common, (REFERENCE_TABLE ? 'Three_product_' : 'Two_product_') + k, k)
          );
        });
        IGBP_VALS.forEach(function (code) {
          metrics.push(
            estimateMetrics(
              common.filter(ee.Filter.eq('Tower_IGBP', code)),
              'PinFlux_IGBP_' + code,
              'PinFlux'
            ).set('class', code)
          );
        });
      }
      return ee.FeatureCollection(metrics);
    })
  )
    return;

  print('Model performance', table(report));

  var names = {
    4: ['step4_test_table', 'step4_metrics_table'],
    5: ['step5_ensemble_table', 'step5_metrics_table'],
    6: ['step6_test_table', 'step6_metrics_table'],
    7: ['step7_test_table', 'step7_metrics_table']
  };
  [detail, report].forEach(function (id, i) {
    var name = formatOutputName(OUTPUT_NAMES[names[n][i]], { year: pool.year });
    Export.table.toDrive({
      collection: table(id),
      description: name + '_' + pool.tag,
      folder: EXPORT_CSV_FOLDER,
      fileFormat: 'CSV'
    });
  });
  if (n === 5)
    ['RF', 'GBDT', 'SVR', 'CART'].forEach(function (k) {
      Export.table.toDrive({
        collection: mainRows.select(KEY_FIELDS.concat([k])),
        description: formatOutputName(OUTPUT_NAMES.step5_single_model_table, { model: k }),
        folder: EXPORT_CSV_FOLDER,
        fileFormat: 'CSV'
      });
    });
}

// =============================================================================
// Global mapping
// =============================================================================

// Each composite uses a complete set of observations from one satellite.

function selectSensor(name) {
  SENSOR = name;
  var isNew = name === 'NOAA-21';
  VIIRS_REF_COL = ee.ImageCollection(isNew ? 'NASA/VIIRS/002/VJ209H1' : 'NASA/VIIRS/002/VNP09H1');
  LST_DAY = ee.ImageCollection(isNew ? 'NASA/VIIRS/002/VJ221A1D' : 'NASA/VIIRS/002/VNP21A1D');
  LST_NIGHT = ee.ImageCollection(isNew ? 'NASA/VIIRS/002/VJ221A1N' : 'NASA/VIIRS/002/VNP21A1N');
}
function yearDates(y) {
  var cursor = Date.UTC(y, 0, 1),
    end = Date.UTC(y + 1, 0, 1),
    rows = [];
  while (cursor < end) {
    var start = new Date(cursor).toISOString().slice(0, 10);
    cursor = Math.min(end, cursor + 86400000 * 8);
    if (cursor <= Date.now()) rows.push(start);
  }
  return rows.reverse();
}
// Retrieve the seven source calendars once, including the preceding December.
function sourceCalendar(year) {
  var start = ee.Date.fromYMD(year - 1, 12, 1);
  var end = ee.Date.fromYMD(year + 1, 1, 1);
  var sources = {ERA5: ERA5};
  ['VNP', 'VJ2'].forEach(function (prefix) {
    ['09H1', '21A1D', '21A1N'].forEach(function (product) {
      var key = prefix + product;
      sources[key] = ee.ImageCollection('NASA/VIIRS/002/' + key);
    });
  });
  var dates = {};
  Object.keys(sources).forEach(function (key) {
    dates[key] = sources[key].filterDate(start, end).aggregate_array('system:time_start');
  });
  var raw = ee.Dictionary(dates).getInfo();
  var counts = {};
  Object.keys(sources).forEach(function (key) {
    check(Array.isArray(raw[key]), 'Missing source calendar for ' + key);
    var days = {};
    raw[key].forEach(function (time) {
      var day = Math.floor(time / 86400000);
      days[day] = (days[day] || 0) + 1;
    });
    counts[key] = days;
  });
  return counts;
}

function periodSensor(text, calendar) {
  var day = 86400000;
  var t = new Date(text + 'T00:00:00Z');
  var y = t.getUTCFullYear(), m = t.getUTCMonth();
  var first = t.getTime() / day;
  var end = Math.min(first + 8, Date.UTC(y + 1, 0, 1) / day);
  var previous = first === Date.UTC(y, 0, 1) / day ? Date.UTC(y - 1, 0, 1) / day + 360 : first - 8;
  var lastDay = new Date(Date.UTC(y, m, 0)).getUTCDate();
  var prior = Date.UTC(y, m - 1, Math.min(t.getUTCDate(), lastDay)) / day;
  function complete(key, from) {
    for (var i = from; i < end; i++) {
      if (!calendar[key][i]) return false;
    }
    return true;
  }
  function satellite(prefix) {
    var sr = calendar[prefix + '09H1'];
    check(!(sr[first] > 1 || sr[previous] > 1), 'Ambiguous reflectance for ' + text);
    return sr[first] === 1 && sr[previous] === 1 &&
      complete(prefix + '21A1D', first) && complete(prefix + '21A1N', first);
  }
  if (!complete('ERA5', prior)) return null;
  if (satellite('VNP')) return 'Suomi-NPP';
  return satellite('VJ2') ? 'NOAA-21' : null;
}

// Match completed images by collection and running exports by their destination or name.
function occupiedPeriods(target) {
  var occupied = activeDescriptions();
  var ids = ee.ImageCollection(target).aggregate_array('system:index').getInfo();
  check(Array.isArray(ids), 'Cannot read the output collection.');
  ids.forEach(function (id) { occupied[id] = true; });
  return occupied;
}

function planYear(year, target) {
  check(typeof year === 'number' && year % 1 === 0 && year >= 2012 && year <= 9999,
        'Set MAP_YEAR to a VIIRS year.');
  var periods = yearDates(year);
  if (!periods.length) return [];
  var occupied = occupiedPeriods(target);
  var missing = periods.filter(function (d) { return !occupied[imageName(d)]; });
  if (!missing.length) return [];
  var calendar = sourceCalendar(year);
  var ready = [];
  missing.forEach(function (d) {
    var sensor = periodSensor(d, calendar);
    if (sensor) ready.push({date: d, sensor: sensor});
  });
  return ready;
}

function predictRouteImage(image, bundle, bands) {
  var svm = image;
  bands.forEach(function (n) {
    var mn = ee.Number(bundle.stats.get(n + '_min')),
      mx = ee.Number(bundle.stats.get(n + '_max'));
    svm = svm.addBands(
      image
        .select(n)
        .subtract(mn)
        .divide(mx.subtract(mn).max(1e-6))
        .clamp(0, 1)
        .rename(n + '_svm')
    );
  });
  var predictions = bundle.models.map(function (model, i) {
    return (i === 2 ? svm.select(makeSvmBandNames(bands)) : image.select(bands))
      .classify(model)
      .rename('p');
  });
  var mean = predictions[0].multiply(0);
  predictions.forEach(function (p, i) {
    mean = mean.add(p.multiply(ee.Number(bundle.weights.get(i))));
  });
  return mean
    .max(0)
    .rename('GPP')
    .addBands(ee.ImageCollection.fromImages(predictions).reduce(ee.Reducer.stdDev()).rename('Spread'));
}

function productionHeads(pool) {
  check(pool.stage === 8 && pool.purpose === 'production', 'Step8 requires the production fit');
  var heads = {};
  ROUTES.forEach(function (r) {
    var head = memberBundle(pool, r, false);
    head.weights = checkpointWeights(pool, r);
    heads[r] = head;
  });
  return heads;
}
// Step 8 stores one parameter vector per land pixel on the native export grid.
// Main uses the annual IGBP indicators. Fallback uses only soil and elevation.
// The optical and weather responses are evaluated for every composite.
function pinGrid() {
  var bounds = [-20015109.354, -6671703, 20015109.354, 9451579];
  var s = 463.3127165279165;
  return {crs: 'SR-ORG:6974', transform: [s, 0, Math.floor(bounds[0]/s)*s, 0, -s, Math.ceil(bounds[3]/s)*s],
    region: ee.Geometry.Rectangle(bounds, 'SR-ORG:6974', false)};
}

function pinSourceVersion(id) {
  var meta = metadata(id);
  check(meta && (meta.updateTime || meta.version), 'Missing source version for ' + id);
  return String(meta.updateTime ? Date.parse(meta.updateTime.slice(0,23) + 'Z') :
                Math.floor(Number(meta.version) / 1000));
}

function pinAssetInfo(year, specs) {
  var lc = ee.ImageCollection('MODIS/061/MCD12Q1');
  var y = Math.min(year, ee.Date(lc.aggregate_max('system:time_start')).get('year').getInfo());
  var ids = lc.filter(ee.Filter.calendarRange(y - 1, y, 'year')).sort('system:time_start')
    .aggregate_array('system:index').getInfo();
  check(ids.length && Number(ids[ids.length-1].slice(0,4)) === y, 'Missing annual land cover');
  var src = [parameterTable('production'), ASSET.mappingSoil, 'USGS/GMTED2010_FULL',
    'MODIS/006/MOD44W/2015_01_01'].concat(ids.map(function (v) {return 'MODIS/061/MCD12Q1/' + v;}));
  var names = specs.Main.param_names;
  check(names.length === 11 && names.join('|') === specs.Fallback.param_names.join('|'), 'PIN band order');
  var tag = 'PIN11_' + y, id = PIN_GRID_FOLDER + '/' + tag;
  return {id:id, year:y, name:tag, names:names,
    key:['pin11_grid_v1', y, names.join('|'), IGBP_VALS.join(',')].concat(src.map(function (s) {
      return s + '@' + pinSourceVersion(s);
    })).join('|')};
}

function annualPinImage(info, specs) {
  var base = annualSurface(ee.Date.fromYMD(info.year, 1, 1));
  var soil = ee.Image(ASSET.mappingSoil);
  var staticBands = soil.select(['SOC_30cm','Nitrogen_30cm','Texture_30cm'])
    .addBands(ee.Image('USGS/GMTED2010_FULL').select('mea').rename('ELEV_m'))
    .addBands(base.oneHot).setDefaultProjection(GRID).updateMask(base.land);
  function parameters(spec, mask) {
    return ee.Image.cat(pinParameters(staticBands.updateMask(mask), spec, true))
      .rename(info.names).toDouble().setDefaultProjection(GRID);
  }
  return ee.ImageCollection.fromImages([parameters(specs.Main, base.main),
    parameters(specs.Fallback, base.main.not())]).mosaic().setDefaultProjection(GRID)
    .set({pin_key:info.key, land_cover_year:info.year, pin_weights:parameterTable('production'),
      mapping_soil:ASSET.mappingSoil, pin_grid_version:'pin11_grid_v1'});
}

function exportPinGrid(info, specs) {
  var g = pinGrid();
  Export.image.toAsset({image:annualPinImage(info, specs), description:info.name, assetId:info.id,
    crs:g.crs, crsTransform:g.transform, region:g.region, maxPixels:4e9, pyramidingPolicy:{'.default':'sample'}});
}

// Compare all eleven bands, including missing pixels, with the network evaluated in place.
function checkPinGrid(info, specs) {
  var g = pinGrid(), image = ee.Image(info.id);
  var meta = image.getInfo(), props = meta.properties, b = meta.bands;
  check(props.pin_key === info.key && b.map(function (v) {return v.id;}).join('|') === info.names.join('|'),
        'PIN sources changed. Build a new grid in a separate folder.');
  check(b.every(function (v) {
    return v.crs === g.crs && v.dimensions.join(',') === '86400,34800' &&
      v.data_type.precision === 'double' && v.crs_transform.every(function(x,i) {return Math.abs(x-g.transform[i])<1e-8;});
  }), 'Unexpected PIN parameter grid');
  var points = [[-72.25,42.35],[-60,-5],[20,0],[135.05,-25.05],[105,25],[20,50],[-100,40],
    [-71.06,42.36],[-73.99,40.75],[-87.63,41.88],[116.4,39.91],[139.74,35.68],
    [11,25],[8,26],[25,25],[60,30],[-41.853,76.171],[-30,0],[0,-55],[155,8]];
  var expected = annualPinImage(info, specs);
  var err = image.unmask(-9999,false).subtract(expected.unmask(-9999,false)).abs()
    .reduce(ee.Reducer.max()).rename('err');
  var route = annualSurface(ee.Date.fromYMD(info.year,1,1)).main.updateMask(expected.select(0).mask());
  var rows = err.addBands(route.unmask(-1,false).rename('route')).sampleRegions({
    collection:ee.FeatureCollection(points.map(function(p) {return ee.Feature(ee.Geometry.Point(p));})),
    projection:ee.Projection(g.crs,g.transform), geometries:false, tileScale:4
  }).getInfo().features;
  check(rows.length === points.length && rows.every(function (r) {return typeof r.properties.err === 'number' && r.properties.err <= 1e-12;}) &&
    [-1,0,1].every(function (v) {return rows.some(function (r) {return r.properties.route === v;});}),
    'Check Main, Fallback and masked PIN samples');
  return image;
}

function preparePinGrid(specs) {
  var info = pinAssetInfo(MAP_YEAR, specs);
  if (!exists(info.id)) {
    if (room() && !activeDescriptions()[info.name]) {
      exportPinGrid(info, specs);
      submitted++;
    }
    print('Step 8 uses the annual parameter image. Run Step 8 again after its export completes.', info.id);
    return null;
  }
  info.image = checkPinGrid(info, specs);
  return info;
}

function outputImage(text, specs, heads, cal, grid) {
  var d = ee.Date(text),
    end = getEightDayEndExclusive(d),
    input = inputImage(d);
  var main = input.select('ROUTE_MAIN'),
    light = input.select('LIGHT_VALID'),
    lc = input.select('Pixel_IGBP');
  var m = predictRouteImage(
    pinImage(input.updateMask(main.and(light)), specs.Main, grid),
    heads.Main,
    INPUT_BANDS_MAIN
  );
  var f = predictRouteImage(
    pinImage(input.updateMask(main.not().and(light)), specs.Fallback, grid),
    heads.Fallback,
    INPUT_BANDS_FALLBACK
  );

  // The two land-cover domains share the VIIRS sinusoidal grid.
  function combine(a, b, name) {
    return ee.ImageCollection.fromImages([a.rename(name).toFloat(), b.rename(name).toFloat()])
      .mosaic()
      .setDefaultProjection(GRID);
  }

  // Bit 7 distinguishes a modelled zero from a zero assigned by the land rule.

  var pred = combine(m.select('GPP'), f.select('GPP'), 'GPP');
  var land = input.select('QC_LAND').eq(1);
  var covered = input.select('SOIL_HAS_DATA').unmask(0, false).eq(1);
  var valid = pred.mask().unmask(0, false).gt(0).and(light).and(land).and(covered);
  var alpha = lc.remap(
    IGBP_VALS,
    IGBP_VALS.map(function (k) {
      return cal.alpha[k] === undefined ? -1 : cal.alpha[k];
    }),
    cal.fallback === null ? -1 : cal.fallback
  );
  var spread = combine(m.select('Spread'), f.select('Spread'), 'Spread');
  var unc = spread
    .multiply(alpha)
    .updateMask(valid.and(alpha.gte(0)))
    .rename('Uncertainty_Calibrated');
  var north = ee.Image.pixelLonLat().select('latitude').gt(80).setDefaultProjection(GRID);
  var fill = zeroWhenMissing(land, light, lc, north, valid);
  var gpp = combine(pred.updateMask(valid), lc.multiply(0).updateMask(fill), 'GPP').updateMask(land);

  // Table 2. Bit 6 records use of the main model. Bit 7 records a model estimate.
  // Assigned zeros have neither bit set. QC remains available over water.
  var estimated = valid.unmask(0, false).toUint8();
  var usedMain = main.unmask(0, false).and(estimated).toUint8();
  var qc = input.select('QC_BASE').unmask(0, false).toUint8()
    .bitwiseOr(usedMain.leftShift(6))
    .bitwiseOr(estimated.leftShift(7))
    .rename('QC_FLAGS');
  var result = gpp
    .multiply(1000)
    .round()
    .clamp(0, 65535)
    .toUint16()
    .addBands(unc.multiply(1000).round().clamp(0, 65535).toUint16());
  result = qc.toUint8().addBands(result).select(['GPP', 'Uncertainty_Calibrated', 'QC_FLAGS']);
  return result.setDefaultProjection(GRID).set({
    version: VERSION,
    workflow: STEP_TAG,
    product_name: 'PinFlux',
    tower_class_source: 'IGBP_code_used_SITE',
    mapping_class_source: 'MCD12Q1_LC_Type1',
    fallback_alpha_scope: 'pooled',
    input_sensor: SENSOR,
    'system:time_start': d.millis(),
    'system:time_end': end.millis(),
    period_start: text,
    period_end_exclusive: end.format('yyyy-MM-dd'),
    period_days: end.difference(d, 'day'),
    GPP_units: 'g C m-2 d-1',
    scale_factor: 0.001,
    QC_FLAGS_scale_factor: 1,
    year: d.get('year'),
    qc_schema: 'PinFlux_Table2',
    qc_flags_description:
      'Bit0 QC_VIIRS_VALID (original EVI2 and NDWI in both periods) | ' +
      'Bit1 QC_LST_VALID (original day and night LST) | Bit2 QC_SOIL_VALID (original SoilGrids) | ' +
      'Bit3 QC_ERA5_VALID (all retained ERA5-Land inputs original) | Bit4 QC_LIGHT_VALID (SZA <= 85 degrees) | ' +
      'Bit5 QC_LAND (land) | Bit6 QC_IGBP_TRAINED (main model used) | Bit7 QC_PRED_VALID (model prediction produced)',
    uncertainty_calibrated_note: 'Member SD scaled by class-specific alpha for Main or pooled alpha for Fallback.',
    Uncertainty_Calibrated_units: 'g C m-2 d-1',
    missing_values: 'Native band masks for GPP and uncertainty. QC_FLAGS is defined throughout the output domain.',
    source_step3: ASSET.source,
    soil_asset: ASSET.mappingSoil,
    training_soil_asset: ASSET.soil,
    soil_profile_weight: 'thickness',
    training_soil_profile_weight: 'thickness_times_bulk_density',
    pin_parameter_asset: parameterTable('production'),
    pin_grid_asset: grid ? grid.id : 'inline',
    pin_grid_year: grid ? grid.year : -1,
    land_cover_rule:
      'Latest valid MCD12Q1 class in target/latest available year and its preceding year; water excluded',

    production_record_sha256: specs.Main.fit_records_sha256,
    fit_purpose: 'production_all_eligible_main_domain',
    calibration_source: calibrationId(),
    fallback_bias_correction: 'not_applied',
    ensemble_members: 'RF|GBDT|SVR',

    unsupported_uncertainty_classes: cal.unsupported.join(','),
    missing_development_classes: cal.absentInFit.join(','),
    uncertainty_rule: 'tower_class_Main_or_pooled_Fallback_alpha_times_member_SD',
    temporal_statistic: 'mean_daily_GPP_over_actual_period',

    sensor_adaptation: SENSOR === 'NOAA-21' ? 'direct_transfer' : 'native',
    output_status: 'PRODUCTION',
    production_entry: 'Independent reproduction'
  });
}

function zeroWhenMissing(land, light, lc, north, valid) {
  return land.and(valid.not()).and(light.not().or(lc.eq(15)).or(north));
}
// The composite start date identifies the image.
function imageName(periodStart) {
  return 'PIN_GPP_' + periodStart.replace(/-/g, '');
}

function mapPeriods(pool, specs) {
  var target = PATHS.step8_asset_out;
  requireAsset(target);
  var plan = planYear(MAP_YEAR, target);
  if (!plan.length) {
    print('No additional complete intervals are available for', MAP_YEAR);
    return;
  }
  var annual = preparePinGrid(specs);
  if (!annual) return;
  var cal = loadCalibration(), heads = productionHeads(pool);
  var grid = pinGrid();
  var occupied = occupiedPeriods(target);
  var dates = [];
  plan.forEach(function (period) {
    var file = imageName(period.date);
    if (occupied[file]) return;
    selectSensor(period.sensor);
    var image = outputImage(period.date, specs, heads, cal, annual);
    Export.image.toAsset({
      image: image,
      description: file,
      assetId: target + '/' + file,
      crs: grid.crs,
      crsTransform: grid.transform,
      region: grid.region,
      maxPixels: 4e9,
      pyramidingPolicy: { GPP: 'mean', Uncertainty_Calibrated: 'mean', QC_FLAGS: 'mode' }
    });
    occupied[file] = true;
    dates.push(period.date);
  });
  print('Composite start dates, newest first', dates);
}

runSelectedStep();
