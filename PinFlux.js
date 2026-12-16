// PinFlux | Eight-day terrestrial gross primary productivity
// Paste into the Earth Engine Code Editor and run. Dates are UTC interval starts.
// Use '' for the most recent map, or enter an available date such as '2019-07-04'.
var START_DATE = '';
var ROOT = 'projects/globalecology-486921/assets/';
var archive = ee.ImageCollection(ROOT + 'GPP_full_land_coverage');
var updates = ee.ImageCollection(ROOT + 'PIN_GPP');
var timeKey = 'system:time_start';

function flag(byte, n) {
  return byte.rightShift(n).bitwiseAnd(1);
}
function readMap(image, archived) {
  var g = image.select('GPP');
  var u = image.select('Uncertainty_Calibrated');
  var q = image.select('QC_FLAGS').toUint8();
  if (archived) {
    g = g.updateMask(g.neq(-32768));
    u = u.updateMask(u.neq(-32768));
    // Translate the archive bit positions into the order used in the guide.
    q = flag(q, 0).add(flag(q, 1).leftShift(1))
      .add(flag(q, 7).leftShift(2)).add(flag(q, 6).leftShift(3))
      .add(flag(q, 3).leftShift(4)).add(flag(q, 4).leftShift(5))
      .add(flag(q, 2).leftShift(6)).add(flag(q, 5).leftShift(7)).toUint8();
  }
  var start = image.date();
  var january = ee.Date.fromYMD(start.get('year').add(1), 1, 1);
  var end = ee.Date(start.advance(8, 'day').millis().min(january.millis()));
  var scale = ee.Number(ee.Algorithms.If(image.propertyNames().contains('scale_factor'),
    image.get('scale_factor'), 0.001));
  return g.multiply(scale).rename('GPP')
    .addBands(u.multiply(scale).rename('Uncertainty_Calibrated'))
    .addBands(q.rename('QC_FLAGS'))
    .set({'system:time_start': start.millis(), 'system:time_end': end.millis(),
      period_start: start.format('yyyy-MM-dd'), period_end_exclusive: end.format('yyyy-MM-dd'),
      period_days: end.difference(start, 'day'), units: 'g C m-2 d-1',
      source_asset: image.id()});
}

// Keep one map per start date. An update replaces the archive for the same interval.
var remaining = ee.ImageCollection(ee.Join.inverted().apply(archive, updates,
  ee.Filter.equals({leftField: timeKey, rightField: timeKey})));
var pinFlux = remaining.map(function (im) { return readMap(im, true); })
  .merge(updates.map(function (im) { return readMap(im, false); })).sort(timeKey);
var maps = START_DATE ? pinFlux.filterDate(START_DATE, ee.Date(START_DATE).advance(1, 'day')) :
  pinFlux.sort(timeKey, false).limit(1);
print('Available interval starts (UTC)', pinFlux.aggregate_array('period_start'));
Map.setCenter(0, 20, 2);
maps.size().evaluate(function (n, error) {
  if (error) { print('Earth Engine could not read the collection.', error); return; }
  if (!n) { print('No map starts on this date. Choose an available interval start.'); return; }
  var image = ee.Image(maps.first());
  var valid = flag(image.select('QC_FLAGS'), 7);
  print('Selected interval', image.toDictionary(['period_start', 'period_end_exclusive',
    'period_days', 'units', 'source_asset']));
  Map.addLayer(image.select('GPP'), {min: 0, max: 12,
    palette: ['ffffe5','d9f0a3','78c679','238443','004529']}, 'PinFlux GPP');
  Map.addLayer(image.select('Uncertainty_Calibrated'), {min: 0, max: 5,
    palette: ['fff7ec','fdd49e','fc8d59','b30000']}, 'Calibrated uncertainty', false);
  Map.addLayer(image.select('GPP').updateMask(valid), {min: 0, max: 12,
    palette: ['ffffe5','d9f0a3','78c679','238443','004529']}, 'Model estimates only', false);
});
