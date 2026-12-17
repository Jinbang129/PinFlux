// PinFlux Explorer | Global Ecology Group, University of New Hampshire
var EXPLORER_LC_LAST_YEAR=2024;
var production=(function(){
function getEightDayEndExclusive(startDate) {
  var start = ee.Date(startDate);
  var nominalEnd = start.advance(8, 'day');
  var nextYearStart = ee.Date.fromYMD(start.get('year'), 1, 1).advance(1, 'year');
  return ee.Date(nominalEnd.millis().min(nextYearStart.millis()));
}

function getPreviousEightDayStart(targetDate) {
  var date = ee.Date(targetDate);
  var yearStart = ee.Date.fromYMD(date.get('year'), 1, 1);
  return ee.Date(ee.Algorithms.If(
    date.millis().eq(yearStart.millis()),
    yearStart.advance(-1, 'year').advance(360, 'day'),
    date.advance(-8, 'day')
  ));
}

function getSolarZenithAngle(date, geometry) {
  var centid = date.getRelative('day', 'year');
  var lat = ee.Image.pixelLonLat().select('latitude').multiply(Math.PI/180);
  var gamma = ee.Image(2).multiply(Math.PI).multiply(ee.Number(centid).add(284)).divide(365).sin();
  var decl = ee.Image(23.45).multiply(Math.PI/180).multiply(gamma);
  var cosSZA = lat.sin().multiply(decl.sin()).add(lat.cos().multiply(decl.cos()));
  return cosSZA.clamp(-1,1).acos().multiply(180/Math.PI);
}

function getClimatologyImage(doy) {
  var climKeyDoy = ee.Number(doy).subtract(1).divide(8).floor().multiply(8).add(1);
  var imageId = ee.String('VIIRS_Climatology_DOY_').cat(climKeyDoy.format('%03d'));
  var col = CLIMATOLOGY_COL.filter(ee.Filter.eq('system:index', imageId));
  return ee.Image(ee.Algorithms.If(
    col.size().gt(0),
    col.first().select(['EVI2_idx','NDWI_idx']),
    ee.Image.constant([0,0]).rename(['EVI2_idx','NDWI_idx']).updateMask(ee.Image(0))
  ));
}

function calcViirsIndicesAndQC(img, climImg) {
  img = ee.Image(img); climImg = ee.Image(climImg);

  var nir = img.select('SurfReflect_I2').toFloat();
  var red = img.select('SurfReflect_I1').toFloat();
  var swir = img.select('SurfReflect_I3').toFloat();
  var evi2 = nir.expression('2.5*(NIR-Red)/(NIR+2.4*Red+1.0)',{'NIR':nir,'Red':red}).rename('EVI2_idx');
  var ndwi = nir.subtract(swir).divide(nir.add(swir)).rename('NDWI_idx');
  var validMask = evi2.gte(-1).and(evi2.lte(1)).and(ndwi.gte(-1)).and(ndwi.lte(1));

  var ndviDenom = nir.add(red);
  var ndvi = nir.subtract(red).divide(ndviDenom);
  var nirvMask = validMask
    .and(ndviDenom.abs().gt(1e-6))
    .and(ndvi.gte(-1)).and(ndvi.lte(1))
    .and(nir.gte(-0.01)).and(nir.lte(1.6))
    .and(red.gte(-0.01)).and(red.lte(1.6));
  var nirv = ndvi.multiply(nir).rename('NIRv').updateMask(nirvMask);

  return evi2.addBands(ndwi).updateMask(validMask).addBands(nirv);
}

function processERA5(start, end) {
  start = ee.Date(start); end = ee.Date(end);
  var eraFiltered = ERA5.filterDate(start, end);
  var bandNames = ['SR_Wm2','VPD_kPa','SM_0_28cm','SM_0_100cm','Tmax_K','Tmin_K','Precip_mm','Precip_1mo','Tskin_Day_K','Tskin_Night_K'];
  var emptyImage = ee.Image.constant(ee.List.repeat(0, bandNames.length)).rename(bandNames).updateMask(ee.Image(0));
  return ee.Algorithms.If(eraFiltered.size().eq(0), emptyImage, (function(){
    var m = eraFiltered.mean();
    var sm1 = m.select('volumetric_soil_water_layer_1');
    var sm2 = m.select('volumetric_soil_water_layer_2');
    var sm3 = m.select('volumetric_soil_water_layer_3');
    var sm28  = m.expression('(7*L1+21*L2)/28',{'L1':sm1,'L2':sm2}).rename('SM_0_28cm');
    var sm100 = m.expression('(7*L1+21*L2+72*L3)/100',{'L1':sm1,'L2':sm2,'L3':sm3}).rename('SM_0_100cm');
    var sr    = m.select('surface_solar_radiation_downwards_sum').divide(86400).rename('SR_Wm2');

    var tMax  = m.select('temperature_2m_max').rename('Tmax_K');
    var tMin  = m.select('temperature_2m_min').rename('Tmin_K');

    var tskinDay   = m.select('skin_temperature_max').rename('Tskin_Day_K');
    var tskinNight = m.select('skin_temperature_min').rename('Tskin_Night_K');

    var tempC = m.select('temperature_2m').subtract(273.15);
    var dewC  = m.select('dewpoint_temperature_2m').subtract(273.15);
    var vpd   = tempC.expression('0.6108*exp((17.27*T)/(T+237.3))',{'T':tempC})
                  .subtract(dewC.expression('0.6108*exp((17.27*T)/(T+237.3))',{'T':dewC})).max(0).rename('VPD_kPa');
    var precip = eraFiltered.select('total_precipitation_sum').sum().multiply(1000).rename('Precip_mm');
    var p1m = ERA5.filterDate(start.advance(-1,'month'),start).select('total_precipitation_sum').sum().multiply(1000).rename('Precip_1mo');
    return sr.addBands(vpd).addBands(sm28).addBands(sm100).addBands(tMax).addBands(tMin)
      .addBands(precip).addBands(p1m)
      .addBands(tskinDay).addBands(tskinNight).toFloat();
  })());
}

function processLST(collection, start, end, outputName) {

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
    out = out.addBands(
      igbpImage.eq(IGBP_VALS[i]).rename(IGBP_ONE_HOT_BANDS[i])
    );
  }
  return out.toFloat();
}

var PROJECT='globalecology-486921', MAX_SOLAR_ZENITH=85;
var ASSET={
  soil:'projects/'+PROJECT+'/assets/GPP_inputs_static/soilgrids_mean_30cm_staged_v9_axis_gpp_sites_v2',
  lstFit:'projects/'+PROJECT+'/assets/all_sites_8day_outputs/LstTskinFit_AllYears',
  climatology:'projects/'+PROJECT+'/assets/meteologic_images'
};
var IGBP_VALS=[1,2,3,4,5,6,7,8,9,10,11,12,14];
var IGBP_ONE_HOT_BANDS=IGBP_VALS.map(function(n){return 'IGBP_'+n;});
var ERA5=ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR');
var GRID=ee.ImageCollection('NASA/VIIRS/002/VNP09H1').first().select('SurfReflect_I1').projection();
var WATER_MASK=ee.Image('MODIS/006/MOD44W/2015_01_01').select('water_mask');
var CLIMATOLOGY_COL=ee.ImageCollection(ASSET.climatology);
var VIIRS_REF_COL,LST_DAY,LST_NIGHT;
var EVI2_DELTA_BAND='EVI2_delta_1period';
function exactIndices(date){
  var col=VIIRS_REF_COL.filterDate(date,ee.Date(date).advance(1,'day'));
  return ee.Image(ee.Algorithms.If(col.size().gt(0),calcViirsIndicesAndQC(ee.Image(col.first()),ee.Image(0)).select(['EVI2_idx','NDWI_idx']),
    ee.Image.constant([0,0]).rename(['EVI2_idx','NDWI_idx']).updateMask(ee.Image(0)))).setDefaultProjection(GRID);
}
function filledIndices(date){
  date=ee.Date(date);var current=exactIndices(date),prev=exactIndices(getPreviousEightDayStart(date));
  var local=current.focal_mean({radius:5,kernelType:'square',units:'pixels',iterations:1});
  var clim=getClimatologyImage(date.getRelative('day','year').add(1));
  return current.unmask(prev).unmask(local).unmask(clim).unmask(0,false)
    .addBands(current.mask().reduce(ee.Reducer.min()).unmask(0,false).rename('SOURCE_ORIGINAL'));
}
function inputImage(date){
  date=ee.Date(date);var end=getEightDayEndExclusive(date),prevDate=getPreviousEightDayStart(date);
  var current=filledIndices(date),previous=filledIndices(prevDate);
  var delta=current.select('EVI2_idx').subtract(previous.select('EVI2_idx')).rename(EVI2_DELTA_BAND);
  var era=ee.Image(processERA5(date,end)).select(['SR_Wm2','VPD_kPa','Precip_mm','Precip_1mo','SM_0_100cm','Tskin_Day_K','Tskin_Night_K']);
  var eraValid=era.select(['SR_Wm2','VPD_kPa','Precip_mm','Precip_1mo','SM_0_100cm']).mask().reduce(ee.Reducer.min()).unmask(0);
  era=era.setDefaultProjection(ERA5.first().projection());
  era=era.unmask(era.focal_mean({radius:5,kernelType:'circle',units:'pixels',iterations:5}));
  var day=ee.Image(processLST(LST_DAY,date,end,'LST_Day_K')),night=ee.Image(processLST(LST_NIGHT,date,end,'LST_Night_K'));
  var lstValid=day.mask().and(night.mask()).unmask(0),fit=ee.Image(ASSET.lstFit);
  day=day.unmask(era.select('Tskin_Day_K').multiply(fit.select('slope_day')).add(fit.select('intercept_day')));
  night=night.unmask(era.select('Tskin_Night_K').multiply(fit.select('slope_night')).add(fit.select('intercept_night')));
  var soil=ee.Image(ASSET.soil),lcCol=ee.ImageCollection('MODIS/061/MCD12Q1');
  var year=ee.Number(date.get('year')).min(EXPLORER_LC_LAST_YEAR);
  var lc=ee.Image(lcCol.filter(ee.Filter.calendarRange(year,year,'year')).first()).select('LC_Type1').rename('Pixel_IGBP');
  var land=WATER_MASK.unmask(0).eq(0).and(lc.gte(1)).and(lc.lte(16)).setDefaultProjection(GRID);
  var oneHot=buildIgbpOneHotImage(lc);
  var image=current.select(['EVI2_idx','NDWI_idx']).addBands(delta).addBands(era).addBands(day).addBands(night)
    .addBands(soil.select(['SOC_30cm','Nitrogen_30cm','Texture_30cm'])).addBands(ee.Image('USGS/GMTED2010_FULL').select('mea').rename('ELEV_m'))
    .addBands(oneHot).addBands(lc).setDefaultProjection(GRID).updateMask(land);
  var direct=current.select('SOURCE_ORIGINAL').and(previous.select('SOURCE_ORIGINAL'));
  var light=getSolarZenithAngle(date,null).lte(MAX_SOLAR_ZENITH).setDefaultProjection(GRID);
  var main=lc.remap(IGBP_VALS,IGBP_VALS.map(function(){return 1;}),0).eq(1);
  var qc=direct.toUint8().add(lstValid.toUint8().leftShift(1)).add(soil.select('QC_SOIL_VALID').unmask(0).eq(1).toUint8().leftShift(2))
    .add(eraValid.toUint8().leftShift(3)).add(light.toUint8().leftShift(4)).add(land.toUint8().leftShift(5)).add(main.toUint8().leftShift(6));
  return image.addBands(qc.rename('QC_BASE').updateMask(land)).addBands(light.rename('LIGHT_VALID')).addBands(main.rename('ROUTE_MAIN'));
}
return {
  grid:GRID,
  climatology:getClimatologyImage,
  getEnd:getEightDayEndExclusive,
  inputs:function(text){
    var replacement=text>='2026-11-01';
    VIIRS_REF_COL=ee.ImageCollection(replacement?'NASA/VIIRS/002/VJ209H1':'NASA/VIIRS/002/VNP09H1');
    LST_DAY=ee.ImageCollection(replacement?'NASA/VIIRS/002/VJ221A1D':'NASA/VIIRS/002/VNP21A1D');
    LST_NIGHT=ee.ImageCollection(replacement?'NASA/VIIRS/002/VJ221A1N':'NASA/VIIRS/002/VNP21A1N');
    return inputImage(ee.Date(text));
  }
};
})();
var SOIL_ASSET='projects/globalecology-486921/assets/GPP_inputs_static/soilgrids_mean_30cm_staged_v9_axis_gpp_sites_v2';
var SOIL=ee.Image(SOIL_ASSET);
var palette=['ffffe5','d9f0a3','78c679','238443','004529'];
var qcLabels=['Original VIIRS reflectance','Original daytime and nighttime LST','Original soil data','Original climate data','Daylight','Land','Main model route','Model estimate available'];
function bit(im,n){return im.toInt().rightShift(n).bitwiseAnd(1);}
function normalizeProduct(im,legacy){
  im=ee.Image(im);var g=im.select('GPP'),u=im.select('Uncertainty_Calibrated'),q=im.select('QC_FLAGS');
  if(legacy){
    g=g.updateMask(g.gt(-9000));u=u.updateMask(u.gt(-9000));
    q=bit(q,0).add(bit(q,1).leftShift(1)).add(bit(q,7).leftShift(2)).add(bit(q,6).leftShift(3))
      .add(bit(q,3).leftShift(4)).add(bit(q,4).leftShift(5)).add(bit(q,2).leftShift(6)).add(bit(q,5).leftShift(7));
  }
  var scale=ee.Number(ee.Algorithms.If(im.propertyNames().contains('scale_factor'),im.get('scale_factor'),0.001));
  return ee.Image(g.multiply(scale).rename('GPP').addBands(u.multiply(scale).rename('Uncertainty_Calibrated'))
    .addBands(q.toUint8().rename('QC_FLAGS')).copyProperties(im,['system:time_start','system:index'])
    .set('_source_asset',im.id()));
}
var archiveSource=ee.ImageCollection('projects/globalecology-486921/assets/GPP_full_land_coverage');
var releaseSource=ee.ImageCollection('projects/globalecology-486921/assets/PIN_GPP');
var older=archiveSource.map(function(im){return normalizeProduct(im,true);});
var newer=releaseSource.map(function(im){return normalizeProduct(im,false);});
var product;
function emptyProduct(){return ee.Image.constant([0,0,0]).rename(['GPP','Uncertainty_Calibrated','QC_FLAGS']).selfMask();}
function productAt(date){var c=product.filterDate(date,ee.Date(date).advance(1,'day'));return ee.Image(ee.Algorithms.If(c.size(),c.first(),emptyProduct()));}
function actualEnd(date){return production.getEnd(ee.Date(date));}
function modisAt(date){
  var c=ee.ImageCollection('MODIS/061/MOD17A2HGF').filterDate(date,ee.Date(date).advance(1,'day'));
  var raw=ee.Image(ee.Algorithms.If(c.size(),c.first(),ee.Image.constant(0).rename('Gpp').selfMask())).select('Gpp');
  return raw.updateMask(raw.lte(3000)).multiply(0.1).divide(actualEnd(date).difference(ee.Date(date),'day')).rename('MOD17');
}
var inputDefs=[
  {label:'None'},
  {label:'EVI2',band:'EVI2_idx',min:-.1,max:.8,unit:'dimensionless'},
  {label:'NDWI',band:'NDWI_idx',min:-.5,max:.5,unit:'dimensionless'},
  {label:'Signed delta EVI2',band:'EVI2_delta_1period',min:-.3,max:.3,unit:'dimensionless'},
  {label:'Solar radiation',band:'SR_Wm2',min:0,max:350,unit:'W m-2'},
  {label:'Daytime LST',band:'LST_Day_K',min:260,max:320,unit:'K'},
  {label:'Nighttime LST',band:'LST_Night_K',min:250,max:310,unit:'K'},
  {label:'VPD',band:'VPD_kPa',min:0,max:4,unit:'kPa'},
  {label:'Antecedent one-month precipitation',band:'Precip_1mo',min:0,max:400,unit:'mm'},
  {label:'Current-period precipitation',band:'Precip_mm',min:0,max:150,unit:'mm'},
  {label:'Root-zone soil moisture (0–100 cm)',band:'SM_0_100cm',min:0,max:.5,unit:'m3 m-3'},
  {label:'Soil organic carbon (0–30 cm)',band:'SOC_30cm',staticSoil:true,min:0,max:100,unit:'g kg-1'},
  {label:'Soil nitrogen (0–30 cm)',band:'Nitrogen_30cm',staticSoil:true,min:0,max:3000,unit:'cg kg-1'},
  {label:'Soil texture: clay + silt (0–30 cm)',band:'Texture_30cm',staticSoil:true,min:0,max:1000,unit:'g kg-1'},
  {label:'Soil original-data flag',band:'QC_SOIL_VALID',staticSoil:true,min:0,max:1,unit:'0 reconstructed; 1 original'},
  {label:'Soil coverage flag',band:'SOIL_HAS_DATA',staticSoil:true,min:0,max:1,unit:'0 unavailable; 1 available'},
  {label:'Elevation',band:'ELEV_m',min:0,max:4000,unit:'m'},
  {label:'Annual land cover',band:'Pixel_IGBP',min:1,max:17,unit:'MCD12Q1 IGBP class'}
];
function inputAt(date){return production.inputs(date);}
function inputLayer(def,date){
  // Static soil is read directly from its saved global raster and pyramids.
  if(def.staticSoil)return displaySoil().select(def.band);
  return inputAt(date).select(def.band);
}
function series(point,from,to){
  var collection=product.filterDate(from,to);
  return ee.FeatureCollection(collection.toList(collection.size().max(1)).map(function(value){
    var im=ee.Image(value),t=ee.Number(im.get('system:time_start'));
    var sample=im.select(['GPP','Uncertainty_Calibrated']).reduceRegion({reducer:ee.Reducer.first(),geometry:point,crs:production.grid,scale:463.3127165279165,maxPixels:1000});
    return ee.Feature(null,sample).set({time:t,date:ee.Date(t).format('yyyy-MM-dd')});
  })).sort('time');
}
var igbpData = [
  {name: '01. ENF: Evergreen Needleleaf', id: 1}, {name: '02. EBF: Evergreen Broadleaf', id: 2},
  {name: '03. DNF: Deciduous Needleleaf', id: 3}, {name: '04. DBF: Deciduous Broadleaf', id: 4},
  {name: '05. MF: Mixed Forests', id: 5},         {name: '06. CSH: Closed Shrublands', id: 6},
  {name: '07. OSH: Open Shrublands', id: 7},      {name: '08. WSA: Woody Savannas', id: 8},
  {name: '09. SAV: Savannas', id: 9},             {name: '10. GRA: Grasslands', id: 10},
  {name: '11. WET: Permanent Wetlands', id: 11},  {name: '12. CRO: Croplands', id: 12},
  {name: '13. URB: Urban/Built-up', id: 13},      {name: '14. CVM: Crop/Nat. Mosaic', id: 14},
  {name: '15. SNO: Snow and Ice', id: 15},        {name: '16. BAR: Barren', id: 16},
  {name: '17. WAT: Water Bodies', id: 17}
];

var gppPalette   = ['#ffffe5','#f7fcb9','#d9f0a3','#addd8e','#78c679','#41ab5d','#238443','#006837','#004529'];
var qcBitPalette = ['#d73027', '#1a9850'];

// Explorer interface
var QC_BITS=[], layerNames=['PinFlux GPP','Uncertainty'];
var shortQC=['VIIRS real obs.','LST valid','Soil valid','Climate valid','Daylight','Land pixel','Main model','Estimate valid'];
var qcUnits=['0 = filled, 1 = observed','0 = filled, 1 = day and night observed','0 = missing source, 1 = original',
  '0 = filled, 1 = original','0 = dark, 1 = daylight','0 = water, 1 = land','0 = fallback, 1 = main','0 = no model estimate, 1 = estimated'];
qcLabels.forEach(function(q,i){
  QC_BITS.push({bit:i,label:shortQC[i],desc:q});
  layerNames.push('QC – Bit'+i+': '+shortQC[i]);
});
var inputNames=['None','EVI2','NDWI','ΔEVI2 (signed)','Solar radiation','LST Day','LST Night','VPD',
  'Precip. (prior month)','Precip. (current)','Soil water (0–100 cm)','SOC (0–30 cm)','Nitrogen (0–30 cm)',
  'Clay + silt (0–30 cm)','Soil data quality','Soil coverage','Elevation','Land cover'];
var INPUT_VAR_DEFS=inputDefs.map(function(d,i){
  if(d.band==='SOC_30cm'){d.unit='dg kg⁻¹';d.max=1000;}
  if(d.band==='Nitrogen_30cm')d.unit='cg kg⁻¹';
  if(d.band==='Texture_30cm')d.unit='g kg⁻¹';
  d.label=inputNames[i];d.src=d.band?'input':'none';return d;
});
var theMap = ui.Map();
theMap.setControlVisibility({all:true});
theMap.setCenter(0, 25, 2);

var sidebar = ui.Panel({
  style:{width:'370px', stretch:'vertical', padding:'12px 14px', backgroundColor:'#f0f2f5', border:'1px solid #ddd'}
});

ui.root.clear();
ui.root.add(ui.SplitPanel({firstPanel:theMap, secondPanel:sidebar, orientation:'horizontal', wipe:false}));

var IGBP_LEGEND_ITEMS = [
  {id:1,name:'ENF: Evergreen Needleleaf',color:'#05450a'},{id:2,name:'EBF: Evergreen Broadleaf',color:'#086a10'},
  {id:3,name:'DNF: Deciduous Needleleaf',color:'#54a708'},{id:4,name:'DBF: Deciduous Broadleaf',color:'#78d203'},
  {id:5,name:'MF: Mixed Forests',color:'#009900'},        {id:6,name:'CSH: Closed Shrublands',color:'#c6b044'},
  {id:7,name:'OSH: Open Shrublands',color:'#dcd159'},     {id:8,name:'WSA: Woody Savannas',color:'#dade48'},
  {id:9,name:'SAV: Savannas',color:'#fbff13'},            {id:10,name:'GRA: Grasslands',color:'#b6ff05'},
  {id:11,name:'WET: Wetlands',color:'#27ff87'},           {id:12,name:'CRO: Croplands',color:'#c24f44'},
  {id:13,name:'URB: Urban/Built-up',color:'#a5a5a5'},     {id:14,name:'CVM: Crop/Nat. Mosaic',color:'#ff6d4c'},
  {id:15,name:'SNO: Snow and Ice',color:'#69fff8'},        {id:16,name:'BAR: Barren',color:'#f9ffa4'},
  {id:17,name:'WAT: Water Bodies',color:'#1c0dff'}
];

function addLcLegendRows(panel) {
  IGBP_LEGEND_ITEMS.forEach(function(item) {
    var row = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'1px 0', padding:'0'}});
    row.add(ui.Label('',{backgroundColor:item.color, width:'12px', height:'12px', margin:'1px 4px 0 0', padding:'0'}));
    row.add(ui.Label(item.id+'. '+item.name, {fontSize:'10px', color:'#333', margin:'0'}));
    panel.add(row);
  });
}

function makeGradientLegend(title, subtitle, minVal, maxVal, palette) {
  var panel = ui.Panel({style:{padding:'6px 10px', backgroundColor:'rgba(255,255,255,0.9)'}});
  panel.add(ui.Label(title,    {fontWeight:'bold', fontSize:'12px', margin:'0 0 2px 0'}));
  panel.add(ui.Label(subtitle, {fontSize:'10px', color:'#888', margin:'0 0 4px 0'}));
  var gradImg = ee.Image.pixelLonLat().select('longitude').add(180).multiply((maxVal-minVal)/360.0).add(minVal);
  panel.add(ui.Thumbnail({image:gradImg.visualize({min:minVal, max:maxVal, palette:palette}), params:{bbox:'-180,-10,180,10', dimensions:'140x11'}, style:{margin:'0', padding:'0'}}));
  panel.add(ui.Panel({
    widgets:[ui.Label(String(minVal),{fontSize:'10px',margin:'0'}), ui.Label(String(maxVal),{fontSize:'10px',margin:'0 0 0 80px'})],
    layout:ui.Panel.Layout.flow('horizontal')
  }));
  return panel;
}

var legendPanel = ui.Panel({style:{position:'bottom-left'}});
theMap.add(legendPanel);

var statusLabel = ui.Label({value:'', style:{position:'top-left', backgroundColor:'rgba(20,100,50,0.7)', color:'white', padding:'3px 8px', fontSize:'10px', shown:false}});
theMap.add(statusLabel);

sidebar.add(ui.Label('🌿 PinFlux Explorer', {fontWeight:'bold', fontSize:'20px', margin:'4px 0 4px 0', color:'#1a3c2e'}));
sidebar.add(ui.Label('Authors: Jinbang Peng, Jingfeng Xiao', {fontSize:'13px', color:'#333', margin:'0 0 6px 0'}));
sidebar.add(ui.Label({
  value: 'Global Ecology Group, University of New Hampshire',
  targetUrl: 'https://globalecology.unh.edu/',
  style: {fontSize:'13px', fontWeight:'bold', color:'#1a5fa8', textDecoration:'underline', margin:'0 0 6px 0'}
}));
sidebar.add(ui.Label({
  value: 'Code and data guide',
  targetUrl: 'https://github.com/Jinbang129/PinFlux',
  style: {fontSize:'12px', color:'#1a5fa8', margin:'0 0 6px 0'}
}));
sidebar.add(ui.Label(
  'PinFlux maps terrestrial gross primary productivity (GPP) every eight days at a nominal resolution of 500 m. It combines VIIRS observations with climate and soil data and measurements from flux towers.',
  {fontSize:'12px', color:'#333', margin:'0 0 10px 0', textAlign:'justify'}
));
sidebar.add(ui.Panel({style:{margin:'0 0 8px 0', border:'0.5px solid #ccc'}}));

// ── §1 Layer Selection ──────────────────────────────────
sidebar.add(ui.Label('1. Layer Selection', {fontWeight:'bold', fontSize:'13px', color:'#333', margin:'0 0 6px 0'}));

var S_LBL = '115px', S_SEL = '200px';

var modelOutputNames = ['None'];
layerNames.forEach(function(n) { if (n !== 'EC Sites' && n !== 'MODIS GPP (Ref)') modelOutputNames.push(n); });

var layerRow1 = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'0 0 5px 0', padding:'0'}});
layerRow1.add(ui.Label('Model Output Layers', {fontSize:'11px', color:'#111', width:S_LBL, margin:'2px 6px 0 0'}));
var overlaySelect = ui.Select({
  items: modelOutputNames, value: 'PinFlux GPP', style: {width:S_SEL, margin:'0'},
  onChange: function(val) { update(); }
});
layerRow1.add(overlaySelect);
sidebar.add(layerRow1);

var inputVarItems = ['None'];
INPUT_VAR_DEFS.forEach(function(d) { if (d.src !== 'none') inputVarItems.push(d.label); });
var currentInputVar = 'None';

var layerRow2 = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'0 0 5px 0', padding:'0'}});
layerRow2.add(ui.Label('Model Input Layers', {fontSize:'11px', color:'#111', width:S_LBL, margin:'2px 6px 0 0'}));
var inputVarSelect = ui.Select({
  items: inputVarItems, value: 'None', style: {width:S_SEL, margin:'0'},
  onChange: function(val) { currentInputVar = val; update(); }
});
layerRow2.add(inputVarSelect);
sidebar.add(layerRow2);

var otherLayerItems = ['None', 'MODIS GPP (Ref)', 'Drought Index (PDSI)', 'Climatology EVI2', 'Climatology NDWI'];
var currentOtherLayer = 'None';

var layerRow3 = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'0 0 4px 0', padding:'0'}});
layerRow3.add(ui.Label('Other Layers', {fontSize:'11px', color:'#111', width:S_LBL, margin:'2px 6px 0 0'}));
var otherLayerSelect = ui.Select({
  items: otherLayerItems, value: 'None', style: {width:S_SEL, margin:'0'},
  onChange: function(val) { currentOtherLayer = val; update(); }
});
layerRow3.add(otherLayerSelect);
sidebar.add(layerRow3);

sidebar.add(ui.Panel({style:{margin:'4px 0 6px 0', border:'0.5px solid #ccc'}}));

// ==================================================

// ==================================================
sidebar.add(ui.Label('2. Time Selection', {fontWeight:'bold', fontSize:'13px', color:'#333', margin:'0 0 6px 0'}));

// The full eight-day calendar is local. The server only determines availability.
var nowUTC=new Date(),firstYear=2012,currentYear=nowUTC.getUTCFullYear();
var currentPeriod=1+Math.floor((nowUTC.getTime()-Date.UTC(currentYear,0,1))/691200000);
var selectedDate=null,latestLC=EXPLORER_LC_LAST_YEAR,available={},periodHasData={};
var yearItems=[],PERIOD_MAX=46,openedMenu='',pickedDate=false;
for(var yy=firstYear;yy<=currentYear;yy++)yearItems.push(String(yy));
var MONTHS_FULL=['January','February','March','April','May','June','July','August','September','October','November','December'];
function pad2(n){return n<10?'0'+n:''+n;}
function periodToLabel(p,shortName){
  var d=new Date(Date.UTC(currentYear,0,1+8*(p-1))),m=MONTHS_FULL[d.getUTCMonth()];
  return 'P'+pad2(p)+'  ('+(shortName?m.slice(0,3):m)+' '+d.getUTCDate()+')';
}
var yearSelectWidget=ui.Button({label:'',onClick:function(){
  openedMenu=openedMenu?'':'year';drawMenu();
},style:{width:S_SEL,color:'#888888',fontSize:'11px',margin:'0',padding:'3px 0'}});
sidebar.add(row('Year',yearSelectWidget));
// Build both controls before the availability queries start.
var periodSelectWidget=ui.Select({items:[],placeholder:'Period',disabled:true,
  style:{width:S_SEL,margin:'0',color:'#888888'},onChange:function(label){
    if(!label)return;
    var p=Number(label.slice(1,3));
    if(!periodHasData[p])return;
    pickedDate=true;openedMenu='';choosePeriod(p);
  }});
sidebar.add(row('Period',periodSelectWidget));
var dateChoices=ui.Panel({style:{shown:false,maxHeight:'190px',margin:'1px 0 3px 0',padding:'0'}});
sidebar.add(dateChoices);
var periodInfoLabel=ui.Label('',{fontSize:'10px',color:'#666',margin:'2px 0 5px 0'});
sidebar.add(periodInfoLabel);
var retryDates=ui.Button({label:'Retry loading dates',onClick:loadAvailableDates,
  style:{shown:false,margin:'0 0 5px 0',padding:'2px',fontSize:'11px'}});
sidebar.add(retryDates);
function ink(ok){return ok?'#000000':'#888888';}
function drawMenu(){
  dateChoices.clear();dateChoices.style().set('shown',!!openedMenu);
  if(!openedMenu)return;
  var line;
  function cell(k){
    var ok=!!available[k],selected=k===currentYear;
    line.add(ui.Button({label:String(k),disabled:!ok,onClick:function(){
      if(!ok)return;
      pickedDate=true;openedMenu='';chooseYear(k);
    },style:{width:'76px',fontSize:'11px',margin:'1px',padding:'2px 0',
      color:ink(ok),fontWeight:selected?'bold':'normal',backgroundColor:selected&&ok?'#dcecf7':'#ffffff'}}));
  }
  for(var i=0;i<yearItems.length;i++){
    if(i%4===0){
      line=ui.Panel({layout:ui.Panel.Layout.flow('horizontal'),style:{margin:'0',padding:'0'}});
      dateChoices.add(line);
    }
    cell(Number(yearItems[yearItems.length-i-1]));
  }
}
var periodKey='';
function paintTime(){
  yearSelectWidget.setLabel(currentYear+'  ▾');
  yearSelectWidget.style().set('color',ink(available[currentYear]));
  // Native Select lists only available dates. Summarize gaps in muted text below it.
  var options=[],gaps=[],start=0;
  for(var p=1;p<=PERIOD_MAX+1;p++){
    if(p<=PERIOD_MAX&&periodHasData[p])options.push(periodToLabel(p,false));
    if(p<=PERIOD_MAX&&!periodHasData[p]){if(!start)start=p;continue;}
    if(start){gaps.push('P'+pad2(start)+(p-1>start?'–P'+pad2(p-1):''));start=0;}
  }
  var ok=!!periodHasData[currentPeriod],key=currentYear+':'+options.join('|');
  if(periodKey!==key){
    periodKey=key;
    periodSelectWidget.setValue(null,false);
    periodSelectWidget.items().reset(options.length?options:[periodToLabel(currentPeriod,false)]);
    periodSelectWidget.setDisabled(!options.length);
    periodSelectWidget.style().set('color',ink(ok));
  }
  periodSelectWidget.setValue(periodToLabel(currentPeriod,false),false);
  periodInfoLabel.setValue(ok?'P'+pad2(currentPeriod)+'  ·  '+periodHasData[currentPeriod]+
    (gaps.length?'    |    Unavailable: '+gaps.join(', '):''):'');
  drawMenu();
}
function choosePeriod(p){
  if(!periodHasData[p])return;
  currentPeriod=p;paintTime();update();
}
function chooseYear(y){
  if(!available[y])return;
  currentYear=Number(y);periodHasData=available[y];
  var valid=Object.keys(periodHasData).map(Number).sort(function(a,b){return a-b;});
  choosePeriod(periodHasData[currentPeriod]?currentPeriod:valid[valid.length-1]);
}
paintTime();

var igbpMaskingLabel = ui.Label('3. Land Cover Masking', {fontWeight:'bold', fontSize:'13px', color:'#333', margin:'0 0 4px 0'});
sidebar.add(igbpMaskingLabel);
var cbRow1 = ui.Panel({style:{stretch:'horizontal', margin:'0 3px 0 0'}});
var cbRow2 = ui.Panel({style:{stretch:'horizontal'}});
sidebar.add(ui.Panel({widgets:[cbRow1,cbRow2], layout:ui.Panel.Layout.flow('horizontal'), style:{width:'100%'}}));
var checkboxes = [];
igbpData.forEach(function(item, i) {
  var cb = ui.Checkbox({label:item.name, value:true, style:{margin:'4px 0', fontSize:'11px'}});
  checkboxes.push({widget:cb, id:item.id});
  if (i < 9) cbRow1.add(cb); else cbRow2.add(cb);
});
var btnRow = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'6px 0 8px 0'}});
btnRow.add(ui.Button({label:'Select All', style:{width:'100px', margin:'0 4px 0 0', padding:'4px 0', textAlign:'center'}, onClick:function(){setAllCB(true);}}));
btnRow.add(ui.Button({label:'Clear All',  style:{width:'100px', margin:'0 4px 0 0', padding:'4px 0', textAlign:'center'}, onClick:function(){setAllCB(false);}}));
btnRow.add(ui.Button({label:'Apply',      style:{width:'100px', padding:'4px 0', margin:'0', textAlign:'center', fontWeight:'bold'}, onClick:function(){readMask();update();}}));
sidebar.add(btnRow);

// ==================================================
// 4. Inspector
// ==================================================
function sidebarHeading(title) {
  sidebar.add(ui.Label(title, {fontWeight:'bold', fontSize:'13px', color:'#333', margin:'4px 0 4px 0'}));
}
sidebarHeading('4. Inspector');

var dataInspectorActive = false;
var siteInspectorActive = false;

var dataInspectorBtn, siteInspectorBtn;

function _resetDataInspectorBtn() {
  dataInspectorBtn.setLabel('🔍 Data Inspector');
  dataInspectorBtn.style().set({backgroundColor:'#f0f2f5', color:'#333'});
}
function _resetSiteInspectorBtn() {
  siteInspectorBtn.setLabel('🌿 EC Site Inspector');
  siteInspectorBtn.style().set({backgroundColor:'#f0f2f5', color:'#333'});
}

dataInspectorBtn = ui.Button({
  label: '🔍 Data Inspector',
  style: {width:'95%', margin:'0 0 4px 0', padding:'4px 0', backgroundColor:'#f0f2f5', color:'#333'},
  onClick: function() {
    dataInspectorActive = !dataInspectorActive;
    if (dataInspectorActive) {
      siteInspectorActive = false;
      _resetSiteInspectorBtn();
      dataInspectorBtn.setLabel('✖ Data Inspector (active)');
      dataInspectorBtn.style().set({backgroundColor:'#c8e2f7', color:'#103e70'});
      inspectorPanel.style().set({shown:true});
      inspectorPanel.clear();
      inspectorPanel.add(ui.Label('Click on the map to sample pixel values.', {fontSize:'11px', color:'#777', margin:'4px 0'}));
    } else {
      _resetDataInspectorBtn();
      inspectorPanel.style().set({shown:false});
      inspectorPanel.clear();
    }
    switchInspector();
    updateMapCursor();
    update();
  }
});
sidebar.add(dataInspectorBtn);

siteInspectorBtn = ui.Button({
  label: '🌿 EC Site Inspector',
  style: {width:'95%', margin:'0 0 4px 0', padding:'4px 0', backgroundColor:'#f0f2f5', color:'#333'},
  onClick: function() {
    siteInspectorActive = !siteInspectorActive;
    if (siteInspectorActive) {
      dataInspectorActive = false;
      _resetDataInspectorBtn();
      siteInspectorBtn.setLabel('✖ Site Inspector (active)');
      siteInspectorBtn.style().set({backgroundColor:'#c3e8d2', color:'#114a2e'});
      inspectorPanel.style().set({shown:true});
      inspectorPanel.clear();
      inspectorPanel.add(ui.Label('Click near an EC tower to view site metadata.', {fontSize:'11px', color:'#777', margin:'4px 0'}));

      loadCatalogue();
    } else {
      _resetSiteInspectorBtn();
      inspectorPanel.style().set({shown:false});
      inspectorPanel.clear();
    }
    switchInspector();
    updateMapCursor();
    update();
  }
});
sidebar.add(siteInspectorBtn);

function updateMapCursor() {
  if (dataInspectorActive || siteInspectorActive) theMap.style().set('cursor', 'crosshair');
  else theMap.style().set('cursor', 'hand');
}

var inspectorPanel = ui.Panel({
  style:{position:'bottom-right', shown:false, backgroundColor:'rgba(255,255,255,0.95)', border:'1px solid #bbb', padding:'8px 10px', width:'320px', maxHeight:'85%'}
});
theMap.add(inspectorPanel);

var IGBP_NAMES = {
  1:'ENF: Evergreen Needleleaf', 2:'EBF: Evergreen Broadleaf', 3:'DNF: Deciduous Needleleaf', 4:'DBF: Deciduous Broadleaf',
  5:'MF: Mixed Forests', 6:'CSH: Closed Shrublands', 7:'OSH: Open Shrublands', 8:'WSA: Woody Savannas',
  9:'SAV: Savannas', 10:'GRA: Grasslands', 11:'WET: Permanent Wetlands', 12:'CRO: Croplands',
  13:'URB: Urban/Built-up', 14:'CVM: Crop/Nat. Mosaic', 15:'SNO: Snow and Ice', 16:'BAR: Barren', 17:'WAT: Water Bodies'
};

var _inspectorSessionId = 0;

var timeStamp=ui.Label('',{fontSize:'11px',margin:'0',color:'#555'});
var lcCol=ee.ImageCollection('MODIS/061/MCD12Q1').select('LC_Type1');
var selectedPoint=null,lastCoordinates=null,currentImage=null,currentTitle='',lastSeries=null;
var seriesId=0,exportId=0,selectedTower=null;
var towers=ee.FeatureCollection('projects/globalecology-486921/assets/PinFlux_EC_sites_summary_261215');
var _ecSitesCache=null,siteLoading=false,pendingClick=null,codes={};
var dates=[],dataReady=false,activeMask=[],inputDate=null,inputStack=null;
var whiteGreen=['#ffffff','#ffffcc','#a8ddb5','#41ab5d','#006837','#004529'];
var moisture=['#8c510a','#f5f5f5','#01665e','#003c30'];
var temperature=['#313695','#74add1','#ffffbf','#f46d43','#a50026'];
var rain=['#fff7fb','#ece7f2','#a6bddb','#2b8cbe','#045a8d'];
var pdsiPalette=['#8b0000','#d73027','#f46d43','#fdae61','#ffffbf','#a6d96a','#1a9850','#006837'];
var colors=[null,whiteGreen,moisture,['#8c510a','#f5f5f5','#006837'],['#ffffb2','#fecc5c','#fd8d3c','#bd0026'],
  temperature,temperature,['#f7fcfd','#ccece6','#66c2a4','#238b45','#00441b'],rain,rain,rain,
  ['#f7f4f9','#d4b9da','#df65b0','#980043','#67001f'],['#f7fcfd','#ccebc5','#7bccc4','#2b8cbe','#084081'],
  ['#ffffd4','#fed98e','#fe9929','#cc4c02','#662506'],qcBitPalette,qcBitPalette,
  ['#006837','#ffffbf','#d9ef8b','#91cf60','#1a9850','#ffffff'],IGBP_LEGEND_ITEMS.map(function(x){return x.color;})];
var gppUnit='g C m⁻² d⁻¹';
function hint(s){return ui.Label(s,{fontSize:'11px',color:'#555',margin:'3px 0 4px 0'});}
function tell(text,bad){
  statusLabel.setValue(text);
  statusLabel.style().set({backgroundColor:bad?'rgba(160,30,30,0.8)':'rgba(20,100,50,0.7)',shown:true});
}
function setAllCB(v){checkboxes.forEach(function(c){c.widget.setValue(v,false);});}
function landCover(){
  var y=Math.min(currentYear,latestLC);
  return ee.Image(lcCol.filter(ee.Filter.calendarRange(y,y,'year')).first()).rename('Pixel_IGBP');
}
function mappedLand(){
  var lc=landCover(),water=ee.Image('MODIS/006/MOD44W/2015_01_01').select('water_mask');
  // Require mapped land even in gaps of MOD44W. Keep reconstructed land values and zero flags.
  return lc.gte(1).and(lc.lte(16)).and(water.unmask(0,false).eq(0));
}
function displaySoil(){
  return SOIL.updateMask(mappedLand());
}
function isClimatology(name){
  return name==='Climatology EVI2'||name==='Climatology NDWI';
}
function displayClimatology(){
  return production.climatology((currentPeriod-1)*8+1).updateMask(mappedLand());
}
function displayProduct(){
  var im=productAt(selectedDate),q=im.select('QC_FLAGS');
  // Only clear land bit 5 over confirmed MCD12Q1 water. Missing classes retain the stored flag.
  var checked=q.where(landCover().eq(17),q.bitwiseAnd(223)).toUint8();
  return im.addBands(checked,null,true);
}
function maskForSelection(){
  if(!activeMask.length)return ee.Image(0);
  if(activeMask.length===17)return ee.Image(1);
  return landCover().remap(activeMask,ee.List.repeat(1,activeMask.length),0);
}
function stack(){
  if(inputDate!==selectedDate){inputDate=selectedDate;inputStack=inputAt(selectedDate);}
  return inputStack;
}
function selectedInput(d){
  if(d.staticSoil)return inputLayer(d,selectedDate);
  if(d.band==='Pixel_IGBP')return landCover();
  return stack().select(d.band);
}
function binaryLegend(title,unit){
  var p=ui.Panel({style:{padding:'6px 10px',backgroundColor:'rgba(255,255,255,0.9)'}});
  p.add(ui.Label(title,{fontWeight:'bold',fontSize:'12px',margin:'0 0 2px 0'}));p.add(hint(unit));
  var row=ui.Panel({layout:ui.Panel.Layout.flow('horizontal')});
  [0,1].forEach(function(x){
    row.add(ui.Label('',{backgroundColor:qcBitPalette[x],width:'20px',height:'20px',margin:'0 4px 0 0',padding:'0'}));
    row.add(ui.Label(String(x),{fontSize:'11px',margin:'2px 16px 0 0'}));
  });p.add(row);return p;
}
function layer(name,image,min,max,pal,unit,opacity,kind){
  return {name:name,image:image,vis:{min:min,max:max,palette:pal},unit:unit,opacity:opacity,kind:kind};
}
function layersForDate(){
  var choice=overlaySelect.getValue(),list=[],date=selectedDate;
  if(choice!=='None'){
    var ix=layerNames.indexOf(choice)-2,im=displayProduct();
    if(ix>=0)list.push(layer(choice,bit(im.select('QC_FLAGS'),ix).rename('QC_'+ix),0,1,qcBitPalette,qcUnits[ix],1,'binary'));
    else list.push(layer(choice,im.select(choice==='PinFlux GPP'?'GPP':'Uncertainty_Calibrated'),0,15,gppPalette,
      choice==='PinFlux GPP'?gppUnit:'Calibrated spread · '+gppUnit,1));
  }
  var n=inputNames.indexOf(currentInputVar);
  if(n>0){
    var d=inputDefs[n],unit=d.unit;
    list.push(layer(d.label,selectedInput(d),d.min,d.max,colors[n],unit,0.75,
      n===17?'land':n===14||n===15?'binary':'continuous'));
  }
  var other=currentOtherLayer;
  if(other==='MODIS GPP (Ref)')list.push(layer(other,modisAt(date),0,15,gppPalette,gppUnit,0.85));
  else if(other==='Drought Index (PDSI)'){
    var c=ee.ImageCollection('GRIDMET/DROUGHT').filterDate(ee.Date(date).advance(-16,'day'),actualEnd(date)).select('pdsi');
    var pdsi=ee.Image(ee.Algorithms.If(c.size(),c.mean(),ee.Image(0).rename('pdsi').selfMask()));
    list.push(layer(other,pdsi,-5,5,pdsiPalette,'GRIDMET · contiguous United States',0.8));
  }else if(isClimatology(other)){
    var evi=other==='Climatology EVI2',def=inputDefs[evi?1:2];
    list.push(layer(other,displayClimatology().select(def.band),def.min,def.max,
      evi?whiteGreen:moisture,'VIIRS eight-day climatology · P'+pad2(currentPeriod),1));
  }
  return list;
}
function showLegend(top){
  legendPanel.clear();if(!top)return;
  if(top.kind==='land'){
    var p=ui.Panel({style:{padding:'6px 10px',backgroundColor:'rgba(255,255,255,0.9)'}});
    p.add(ui.Label('Land cover',{fontWeight:'bold',fontSize:'12px',margin:'0'}));
    p.add(hint('MCD12Q1 · '+Math.min(currentYear,latestLC)));addLcLegendRows(p);legendPanel.add(p);
  }else if(top.kind==='binary')legendPanel.add(binaryLegend(top.name,top.unit));
  else legendPanel.add(makeGradientLegend(top.name,top.unit,top.vis.min,top.vis.max,top.vis.palette));
}
function readMask(){
  activeMask=checkboxes.filter(function(c){return c.widget.getValue();}).map(function(c){return c.id;});
}
function update(){
  if(!dataReady){
    theMap.layers().reset([]);
    if(siteInspectorActive)siteLayer();
    return;
  }
  var previous=selectedDate,priorTitle=currentTitle;selectedDate=periodHasData[currentPeriod];
  igbpMaskingLabel.setValue('3. Land Cover Masking ('+Math.min(currentYear,latestLC)+')');
  var layers=layersForDate(),mask=maskForSelection(),top=layers[layers.length-1];
  theMap.layers().reset([]);currentImage=null;currentTitle='';
  layers.forEach(function(x,i){
    currentImage=x.image.updateMask(mask);currentTitle=x.name;
    theMap.layers().add(ui.Map.Layer(currentImage,x.vis,x.name,true,i?x.opacity:1));
  });
  if(siteInspectorActive)siteLayer();
  showLegend(top);
  tell('P'+pad2(currentPeriod)+' · '+selectedDate+(activeMask.length?'  |  1 image':'  |  No classes selected'),!activeMask.length);
  resetRaster();
  if(dataInspectorActive&&lastCoordinates&&(previous!==selectedDate||isClimatology(priorTitle)||isClimatology(currentTitle))){
    inspectPoint(lastCoordinates);
  }
}
function row(text,widget){
  var r=ui.Panel({layout:ui.Panel.Layout.flow('horizontal'),style:{margin:'0 0 5px 0',padding:'0'}});
  r.add(ui.Label(text,{fontSize:'11px',color:'#111',width:S_LBL,margin:'3px 6px 0 0'}));
  widget.style().set({width:S_SEL,margin:'0'});r.add(widget);return r;
}
function action(text,fn){return ui.Button({label:text,onClick:fn,style:{width:'95%',fontSize:'11px',margin:'2px 0 4px 0',padding:'4px 0'}});}
function detail(){return ui.Panel({style:{shown:false,margin:'4px 0',padding:'0',stretch:'horizontal'}});}
var analysis=detail(),siteTools=detail(),charts=ui.Panel(),csvPanel=ui.Panel();
var siteSelect=ui.Select({items:[],placeholder:'Select a tower'});
var monthNames=['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'];
function dateParts(value,end){
  var panel=ui.Panel({layout:ui.Panel.Layout.flow('horizontal'),style:{padding:'0',margin:'0'}});
  var busy=false,count=0;
  function part(width,margin){
    var box=ui.Select({items:[],style:{width:width+'px',margin:margin,fontSize:'11px'}});
    panel.add(box);return box;
  }
  var y=part(74,'0'),m=part(62,'0 3px'),d=part(54,'0');
  m.items().reset(monthNames);
  function days(day){
    var last=new Date(Date.UTC(+y.getValue(),monthNames.indexOf(m.getValue())+1,0)).getUTCDate();
    if(last!==count){
      var items=[];for(var i=1;i<=last;i++)items.push(pad2(i));
      count=last;d.setValue(null,false);d.items().reset(items);
    }
    d.setValue(pad2(Math.min(day,last)),false);
  }
  function read(){return y.getValue()+'-'+pad2(monthNames.indexOf(m.getValue())+1)+'-'+d.getValue();}
  function set(v){
    busy=true;
    var year=+v.slice(0,4),lo=Math.min(year,+yearItems[0]||year);
    var hi=Math.max(year,(+yearItems[yearItems.length-1]||year)+(end?1:0)),years=[];
    for(var i=lo;i<=hi;i++)years.push(String(i));
    y.setValue(null,false);y.items().reset(years);y.setValue(String(year),false);
    m.setValue(monthNames[+v.slice(5,7)-1],false);days(+v.slice(8));
    busy=false;
    if(plot)checkRange();
  }
  function changed(v){
    if(busy||!v)return;
    busy=true;days(+d.getValue());busy=false;
    clearChart();checkRange();
  }
  set(value);
  y.onChange(changed);m.onChange(changed);d.onChange(changed);
  return {panel:panel,getValue:read,setValue:set};
}
var fromBox=dateParts('2019-01-01',false),toBox=dateParts('2020-01-01',true);
var plot=action('Plot selected map point',plotSeries);
function checkRange(){
  var invalid=fromBox.getValue()>=toBox.getValue();
  plot.setDisabled(invalid);
  plot.setLabel(invalid?'Choose a later end date':(siteInspectorActive?'Plot PinFlux and tower GPP':'Plot selected map point'));
}
siteTools.add(row('EC tower',siteSelect));
var seriesControls=ui.Panel({style:{margin:'0',padding:'0'}});
analysis.add(siteTools);analysis.add(seriesControls);
// Independent time series for mapped and tower GPP.
var mapRange=ui.Panel({style:{margin:'0',padding:'0'}});
mapRange.add(row('Start date',fromBox.panel));mapRange.add(row('End (exclusive)',toBox.panel));
var siteRange=detail(),sitePick='',availabilityToken=0,atPixel,atTower;
var pixelCache={},pinColor='#16834a',towerColor='#bf530b',offColor='#b6bdc1';
function strip(){
  return ui.Panel({layout:ui.Panel.Layout.flow('horizontal'),style:{margin:'0',padding:'0'}});
}
function indexDates(values){
  var coverage={};
  Object.keys(values).forEach(function(d){
    coverage[d.slice(0,4)]=coverage[d.slice(0,7)]=coverage[d]=true;
  });
  return {values:values,coverage:coverage};
}
function requestPixelDays(pt,ts,done){
  // Order matches product.sort('system:time_start'). One point reduction for all GPP images.
  var names=ts.map(function(t){return 'd'+t;});
  var cube=product.select(['GPP']).toBands().rename(names);
  cube.reduceRegion({reducer:ee.Reducer.first(),geometry:pt,crs:production.grid,
    scale:463.3127165279165,maxPixels:1000}).evaluate(function(values,err){
    if(err||!values){done(null);return;}
    var valid={};
    ts.forEach(function(t,i){
      var v=values[names[i]];
      if(hasGpp(v)&&v>=0)valid[iso(t)]=v;
    });
    done(indexDates(valid));
  });
}
function cachedPixel(id){
  var item=pixelCache[id];
  return item&&item.axis===dates?item.data:null;
}
function startSiteDates(){
  var token=++availabilityToken;
  sitePick='';atPixel=undefined;atTower=undefined;
  mapRange.style().set('shown',!siteInspectorActive);
  siteRange.style().set('shown',siteInspectorActive&&!eventOpen);
  if(!siteInspectorActive||eventOpen)return;
  if(!selectedTower){drawSiteDates();return;}
  var id=selectedTower.SITE_ID,pt=selectedPoint,axis=dates;
  atPixel=cachedPixel(id)||undefined;
  drawSiteDates();
  fetchTower(id,function(data){
    if(token!==availabilityToken)return;
    atTower=data?indexDates(data.values):null;drawSiteDates();
  });
  if(!dataReady||!axis.length){atPixel=null;drawSiteDates();return;}
  if(!atPixel)requestPixelDays(pt,axis,function(data){
    if(data)pixelCache[id]={axis:axis,data:data};
    if(token!==availabilityToken||dates!==axis)return;
    atPixel=data;drawSiteDates();
  });
}
function sourceColor(source,key,color){
  if(!source)return '#e6eaee';
  return source.coverage[key]?color:offColor;
}
function siteCell(panel,caption,key,width,current,fn){
  var box=ui.Panel({style:{margin:'0 2px 2px 0',padding:'0',width:width+'px'}});
  var empty=atPixel&&atTower&&!atPixel.coverage[key]&&!atTower.coverage[key];
  box.add(ui.Button({label:caption,onClick:fn,style:{margin:'0',padding:'1px 0',width:width+'px',
    fontSize:'11px',color:empty?'#888888':'#111111',fontWeight:current?'bold':'normal',
    backgroundColor:current?'#b7d9eb':'#ffffff'}}));
  if(selectedTower){
    var line=strip(),w=Math.floor((width-2)/2);
    function bar(c){
      line.add(ui.Panel({style:{margin:'0 1px 0 0',padding:'0',height:'3px',width:w+'px',backgroundColor:c}}));
    }
    bar(sourceColor(atPixel,key,pinColor));bar(sourceColor(atTower,key,towerColor));box.add(line);
  }
  panel.add(box);
}
function drawSiteDates(){
  if(!siteInspectorActive||eventOpen)return;
  siteRange.clear();
  function render(box,end){
    var parts=box.getValue().split('-'),buttons=strip(),prefix=end?'end':'start';
    var labels=[parts[0],monthNames[+parts[1]-1],parts[2]];
    labels.forEach(function(s,i){
      var k=prefix+i;
      siteCell(buttons,s+' ▾',parts.slice(0,i+1).join('-'),[72,60,52][i],sitePick===k,function(){
        sitePick=sitePick===k?'':k;drawSiteDates();
      });
    });
    siteRange.add(row(end?'End (exclusive)':'Start date',buttons));
    if(sitePick.slice(0,prefix.length)!==prefix)return;
    var ix=+sitePick.slice(-1),count=[yearItems.length+(end?1:0),12,new Date(Date.UTC(+parts[0],+parts[1],0)).getUTCDate()][ix];
    var n=ix===2?6:4,w=ix===2?51:76,line;
    function choice(j){
      if((j-1)%n===0){line=strip();siteRange.add(line);}
      var v=ix===0?String(firstYear+count-j):pad2(j);
      var next=parts.slice();next[ix]=v;
      var key=next.slice(0,ix+1).join('-');
      siteCell(line,ix===1?monthNames[j-1]:v,key,w,v===parts[ix],function(){
        var last=new Date(Date.UTC(+next[0],+next[1],0)).getUTCDate();
        next[2]=pad2(Math.min(+next[2],last));
        sitePick='';clearChart();box.setValue(next.join('-'));drawSiteDates();
      });
    }
    for(var j=1;j<=count;j++)choice(j);
  }
  if(selectedTower){
    var legend=strip();
    function tag(s,c){legend.add(ui.Label(s,{color:c,fontSize:'10px',fontWeight:'bold',margin:'0 10px 3px 0'}));}
    tag('━ PinFlux',pinColor);tag('━ Flux tower',towerColor);tag('━ No data','#777777');
    siteRange.add(legend);
    if(atPixel===undefined||atTower===undefined)siteRange.add(hint('Checking eight-day starts…'));
    else if(atPixel===null||atTower===null)siteRange.add(action('Retry unavailable dates',startSiteDates));
    else if(sitePick)siteRange.add(hint('Bars mark eight-day starts. Any date can be a boundary.'));
    else{
      var a=fromBox.getValue(),b=toBox.getValue();
      function n(x){return Object.keys(x.values).filter(function(d){return d>=a&&d<b;}).length;}
      if(a<b)siteRange.add(hint('Eight-day starts in range · PinFlux '+n(atPixel)+' · Tower '+n(atTower)));
    }
  }
  render(fromBox,false);render(toBox,true);
}
seriesControls.add(mapRange);seriesControls.add(siteRange);seriesControls.add(plot);

// Study events are read only when a site is selected in event mode.
var eventInfo={"counts":{"AU-CPR":{"drought":31,"heatwave":13},"AU-GWW":{"drought":36,"heatwave":17},"AU-HOW":{"drought":7,"heatwave":24},"AU-WOM":{"drought":9,"heatwave":13},"BE-DOR":{"drought":20,"heatwave":39},"CA-PB1":{"drought":13,"heatwave":23},"CA-TP3":{"drought":16,"heatwave":18},"CA-TPD":{"drought":19,"heatwave":20},"CH-RH2":{"drought":16,"heatwave":34},"CN-ARO":{"drought":13,"heatwave":28},"CN-DMN":{"drought":22,"heatwave":14},"CN-HA2":{"drought":13,"heatwave":40},"CN-HAW":{"drought":13,"heatwave":40},"CN-HEM":{"heatwave":14},"CN-SB1":{"drought":10,"heatwave":21},"CZ-STN":{"drought":21,"heatwave":35},"DE-LKB":{"drought":20,"heatwave":39},"DE-RNS":{"drought":23,"heatwave":32},"DK-VNG":{"drought":18,"heatwave":19},"ES-AMO":{"drought":17,"heatwave":57},"ES-HEB":{"drought":15,"heatwave":47},"ES-LMA":{"drought":16,"heatwave":49},"GF-GUY":{"drought":17,"heatwave":32},"IT-BCI":{"drought":23,"heatwave":53},"IT-BSN":{"drought":11,"heatwave":40},"JP-API":{"drought":23,"heatwave":25},"JP-TOM":{"drought":16,"heatwave":27},"KR-GMP":{"drought":16,"heatwave":22},"KR-HNM":{"drought":16,"heatwave":23},"KR-HPK":{"drought":13,"heatwave":19},"KR-NJ1":{"drought":15,"heatwave":28},"KR-SCC":{"drought":19,"heatwave":19},"NO-HUR":{"drought":14,"heatwave":25},"NO-IKR":{"drought":18,"heatwave":38},"RU-FY2":{"drought":24,"heatwave":32},"RU-FY4":{"drought":23,"heatwave":34},"SE-DEG":{"drought":16,"heatwave":26},"SN-NKR":{"drought":4,"heatwave":24},"UK-GAB":{"drought":23,"heatwave":25},"UK-HGF":{"drought":17,"heatwave":32},"US-AKN":{"drought":10,"heatwave":25},"US-AR1":{"drought":21,"heatwave":17},"US-DMG":{"drought":16,"heatwave":33},"US-ESM":{"drought":7,"heatwave":19},"US-HWB":{"drought":21,"heatwave":19},"US-NE1":{"drought":18,"heatwave":29},"US-NR1":{"drought":14,"heatwave":29},"US-PFB":{"drought":11,"heatwave":28},"US-PFJ":{"drought":10,"heatwave":27},"US-RLS":{"drought":22,"heatwave":35},"US-SD1":{"drought":16,"heatwave":23},"US-SEG":{"heatwave":34},"US-UIF":{"drought":20,"heatwave":23},"US-VAR":{"drought":17,"heatwave":42},"US-XJR":{"heatwave":37},"US-XRN":{"drought":18,"heatwave":32},"US-XUN":{"drought":17,"heatwave":27},"ZA-UBY":{"drought":13,"heatwave":4}},"asset":"projects/globalecology-486921/assets/PinFlux_Explorer_events_261215"},eventSites=Object.keys(eventInfo.counts).sort();
var inventory=ee.FeatureCollection(eventInfo.asset),eventOpen=false,eventCache={},eventRun=0;
var eventPanel=detail(),eventChoices=ui.Panel(),eventResult=ui.Panel(),eventNote=ui.Label('',{fontSize:'11px',margin:'2px 0 4px 0',color:'#555'});
var DAY_MS=86400000,selectedEvent=null,eventKind=null,eventPicker=null;
var eventToggle=action('▸ Droughts & heatwaves',function(){
  var excluded=selectedTower&&!eventInfo.counts[selectedTower.SITE_ID];
  eventMode(!eventOpen);
  if(eventOpen&&excluded){
    selectedTower=null;selectedPoint=null;pendingClick=null;
    inspectorPanel.clear();inspectorPanel.add(hint('This tower is outside the study inventory. Choose one of the 58 orange sites.'));
  }
  if(eventOpen&&!_ecSitesCache)loadCatalogue();
  if(eventOpen&&selectedTower)loadEventsAt(selectedTower.SITE_ID);
  update();
});
siteTools.add(eventToggle);siteTools.add(eventPanel);
eventPanel.add(hint('ERA5-Land · 2012–2025 · 58 sites in orange\n927 droughts at 55 sites · 1,643 heatwaves at 58 sites'));
eventPanel.add(eventNote);eventPanel.add(eventChoices);eventPanel.add(eventResult);
var allEventCsv=ui.Panel({style:{margin:'1px 0'}});
function inventoryDownload(){
  allEventCsv.clear();
  allEventCsv.add(action('Download all 2,570 events (CSV)',function(){
    allEventCsv.clear();allEventCsv.add(hint('Preparing inventory…'));
    inventory.getDownloadURL('csv',['SITE_ID','event_id','event_kind','start_date','last_date','duration_days','overlapping_compound_days','pred_delta_during','pred_delta_after_24d'],'PinFlux_droughts_heatwaves',function(url,err){
      if(err||!url){inventoryDownload();allEventCsv.add(hint('Download unavailable. Try again.'));return;}
      allEventCsv.clear();allEventCsv.add(ui.Label({value:'Save event inventory (CSV)',targetUrl:url}));
    });
  }));
}
inventoryDownload();
function siteLayer(){
  var fc=eventOpen?towers.filter(ee.Filter.inList('SITE_ID',eventSites)):towers;
  theMap.layers().add(ui.Map.Layer(fc.style({color:'white',width:1,fillColor:eventOpen?'f07800':'red',pointSize:eventOpen?8:5}),{},eventOpen?'Drought and heatwave sites':'EC Sites'));
}
function refreshSites(){
  var id=selectedTower?selectedTower.SITE_ID:null;
  var list=eventOpen?eventSites:Object.keys(codes).sort();
  siteSelect.setValue(null,false);siteSelect.items().reset(list);
  siteSelect.setPlaceholder(eventOpen?'Select a study site':'Select a tower');
  if(id&&list.indexOf(id)>=0)siteSelect.setValue(id,false);
}
function clearEvents(){
  eventRun++;selectedEvent=null;eventKind=null;eventPicker=null;
  eventChoices.clear();eventResult.clear();
  eventNote.setValue('Choose an EC tower above or click near an orange point.');
}
function eventMode(on){
  eventOpen=on;clearChart();clearEvents();
  eventPanel.style().set('shown',on);allEventCsv.style().set('shown',siteInspectorActive&&on);
  seriesControls.style().set('shown',!on);
  startSiteDates();
  eventToggle.setLabel((on?'▾ ':'▸ ')+'Droughts & heatwaves');
  if(_ecSitesCache)refreshSites();
}
function loadEventsAt(id){
  if(!eventOpen)return;
  clearEvents();
  var token=eventRun,c=eventInfo.counts[id];
  if(!c){eventNote.setValue('Outside the 58-site inventory. Select a study site.');return;}
  eventNote.setValue(id+' · Loading events…');
  function receive(fc,err){
    if(token!==eventRun||!eventOpen||!selectedTower||selectedTower.SITE_ID!==id)return;
    var rows=err||!fc||!fc.features?[]:fc.features.map(function(f){return f.properties;});
    var kinds=['drought','heatwave'];
    if(kinds.some(function(k){return rows.filter(function(e){return e.SITE_ID===id&&e.event_kind===k;}).length!==(c[k]||0);})||!rows.length){
      eventNote.setValue('Could not load all events at '+id+'.');
      eventChoices.add(action('Retry event list',function(){loadEventsAt(id);}));return;
    }
    eventCache[id]=fc;
    eventNote.setValue(id+' · '+(c.drought||0)+' droughts · '+c.heatwave+' heatwaves');
    eventKind=ui.Select({items:c.drought?['Drought','Heatwave']:['Heatwave']});
    eventPicker=ui.Select({items:[],style:{fontSize:'11px',width:'95%',margin:'0 0 4px 0'}});
    var byDate={};
    function setKind(value){
      if(!value||token!==eventRun)return;
      var k=value.toLowerCase(),labels=[];byDate={};
      rows.forEach(function(e){
        if(e.event_kind!==k)return;
        var label=e.start_date+'  –  '+e.last_date+'  ·  '+e.duration_days+' d';
        labels.push(label);byDate[label]=e;
      });
      labels.sort();eventPicker.setValue(null,false);eventPicker.items().reset(labels);
      eventPicker.setValue(labels[0],false);showEvent(byDate[labels[0]]);
    }
    eventKind.onChange(setKind);
    eventPicker.onChange(function(label){if(token===eventRun&&byDate[label])showEvent(byDate[label]);});
    eventChoices.add(row('Event type',eventKind));eventChoices.add(eventPicker);
    var first=c.drought?'Drought':'Heatwave';eventKind.setValue(first,false);setKind(first);
  }
  if(eventCache[id])receive(eventCache[id]);
  else inventory.filter(ee.Filter.eq('SITE_ID',id)).sort('start_date').evaluate(receive);
}
function eventTitle(s){return ui.Label(s,{fontWeight:'bold',fontSize:'12px',color:'#194c3b',margin:'5px 0 2px 0'});}
function hasGpp(v){return typeof v==='number'&&isFinite(v);}
function value3(x){return hasGpp(x)?x.toFixed(3):'—';}
function eventBounds(e){
  return [Date.parse(e.start_date),Date.parse(e.last_date)+DAY_MS];
}
function compositeEnd(t){return Math.min(t+8*DAY_MS,Date.UTC(new Date(t).getUTCFullYear()+1,0,1));}
function showEvent(e){
  clearChart();selectedEvent=e;eventResult.clear();
  var drought=e.event_kind==='drought',b=eventBounds(e);
  eventResult.add(hint((drought?'Root-zone soil moisture below the local 20th percentile for ≥16 days.':'Daily maximum temperature above the local 95th percentile for ≥3 days.')+' Reference period 2001–2020.'));
  if(!drought)eventResult.add(hint('Short heatwaves can share a GPP composite with surrounding days.'));
  if(e.overlapping_compound_days)eventResult.add(hint('Days with both drought and heatwave conditions: '+e.overlapping_compound_days+'.'));
  if(e.start_date<'2012-01-01'||e.last_date>'2025-12-31')eventResult.add(hint('Full event dates extend beyond the study window.'));
  var d=e.pred_delta_during,a=e.pred_delta_after_24d;
  if(hasGpp(d)||hasGpp(a)){
    eventResult.add(eventTitle('Study model · change in GPP anomaly'));
    eventResult.add(hint('During   '+value3(d)+'     After   '+value3(a)+'   '+gppUnit));
    eventResult.add(hint('Held-out prediction relative to the 24 days before onset. A dash indicates no paired result.'));
  }else eventResult.add(hint('No paired anomaly change for this event in Fig. 9.'));
  eventResult.add(action('Compare GPP before, during and after',function(){comparePixel(e);}));
  var mapHint=hint('');
  eventResult.add(action('Show first overlapping period on map',function(){
    var times=dates.filter(function(t){return t<b[1]&&compositeEnd(t)>b[0];});
    if(!times.length){mapHint.setValue('No overlapping GPP image available.');return;}
    var t=times[0],y=new Date(t).getUTCFullYear();
    currentYear=y;periodHasData=available[y];pickedDate=true;openedMenu='';
    theMap.setCenter(selectedTower.lon,selectedTower.lat,7);
    choosePeriod(1+(t-Date.UTC(y,0,1))/(8*DAY_MS));
    mapHint.setValue('Map period starts '+iso(t)+'.');
  }));
  eventResult.add(mapHint);
}
function phaseRows(e,features){
  var b=eventBounds(e),edge=[b[0]-24*DAY_MS,b[0],b[1],b[1]+24*DAY_MS];
  var rows=['Before','During','After'].map(function(label,i){
    var start=edge[i],end=edge[i+1],n=0,sum=0;
    features.forEach(function(f){
      var v=f.properties,t=v.time;
      if(!hasGpp(v.GPP)||!hasGpp(t))return;
      var overlap=Math.max(0,Math.min(end,compositeEnd(t))-Math.max(start,t))/DAY_MS;
      n+=overlap;sum+=overlap*v.GPP;
    });
    var r={SITE_ID:e.SITE_ID,event_id:e.event_id,event_kind:e.event_kind,phase:label,first_day:iso(start),last_day:iso(end-DAY_MS),
      covered_days:n,phase_days:(end-start)/DAY_MS};
    if(n)r.mean_GPP=sum/n;
    return r;
  });
  rows.forEach(function(r){if(hasGpp(r.mean_GPP)&&hasGpp(rows[0].mean_GPP))r.change_from_before=r.mean_GPP-rows[0].mean_GPP;});
  return rows;
}
function phaseLine(values,header){
  var line=ui.Panel({layout:ui.Panel.Layout.flow('horizontal'),style:{margin:'0',padding:'1px 0',backgroundColor:header?'#e6f2ef':'#ffffff'}});
  values.forEach(function(v,i){
    line.add(ui.Label(v,{width:['70px','76px','84px','73px'][i],fontSize:'11px',margin:'1px 2px',fontWeight:header?'bold':'normal',color:'#173f35'}));
  });return line;
}
function comparePixel(e){
  clearChart();var token=seriesId,b=eventBounds(e);
  if(!dataReady){charts.add(hint('GPP images unavailable. Retry when the calendar loads.'));return;}
  charts.add(hint('Sampling the PinFlux pixel at '+e.SITE_ID+'…'));
  series(selectedPoint,iso(b[0]-31*DAY_MS),iso(b[1]+24*DAY_MS)).evaluate(function(fc,err){
    if(token!==seriesId||!eventOpen||e!==selectedEvent)return;
    charts.clear();
    if(err||!fc||!fc.features){charts.add(hint('Pixel query failed. Click Compare to retry.'));return;}
    var rows=phaseRows(e,fc.features);
    charts.add(eventTitle('PinFlux pixel · mean GPP ('+gppUnit+')'));
    charts.add(phaseLine(['Phase','Mean','Change','Days'],true));
    rows.forEach(function(r){charts.add(phaseLine([r.phase,value3(r.mean_GPP),value3(r.change_from_before),r.covered_days+'/'+r.phase_days],false));});
    charts.add(hint('Eight-day GPP weighted by overlap. Change is relative to the preceding 24 days. Days show valid coverage. A dash indicates missing data.'));
    charts.add(hint('The before and after windows each span 24 days. Pixel means are distinct from the study anomalies.'));
    csvFor(ee.FeatureCollection(rows.map(function(r){return ee.Feature(null,r);})),e.event_id+'_GPP');
  });
}

analysis.add(charts);analysis.add(csvPanel);analysis.add(allEventCsv);allEventCsv.style().set("shown",false);sidebar.add(analysis);
function clearChart(){seriesId++;charts.clear();csvPanel.clear();lastSeries=null;}
function switchInspector(){
  _inspectorSessionId++;pendingClick=null;clearChart();lastCoordinates=null;selectedPoint=null;
  selectedTower=null;siteSelect.setValue(null,false);eventMode(false);
  analysis.style().set('shown',dataInspectorActive||siteInspectorActive);
  siteTools.style().set('shown',siteInspectorActive);
  checkRange();
  if(dataInspectorActive||siteInspectorActive) finishDrawing();
}
function sample(img,pt,cb){
  img.reduceRegion({reducer:ee.Reducer.first(),geometry:pt,crs:production.grid,scale:463.3127165279165,maxPixels:10000}).evaluate(cb);
}
function inspectPoint(coords){
  if(!selectedDate)return;
  clearChart();lastCoordinates=coords;selectedPoint=ee.Geometry.Point([coords.lon,coords.lat]);
  var token=++_inspectorSessionId,pt=selectedPoint;
  inspectorPanel.clear();inspectorPanel.add(hint('Sampling…'));
  var im=displayProduct().addBands(modisAt(selectedDate)).addBands(landCover());
  var climateTitle=isClimatology(currentTitle)?currentTitle:null;
  if(climateTitle)im=im.addBands(currentImage.rename('climatology_value'));
  sample(im,pt,function(data,error){
    if(token!==_inspectorSessionId||!dataInspectorActive)return;
    if(error||!data){inspectorPanel.clear();inspectorPanel.add(hint('Sample unavailable. Click a different pixel.'));return;}
    data.climateTitle=climateTitle;data.coords=coords;data.year=currentYear;data.doy=8*(currentPeriod-1)+1;data.loading=true;
    renderInspector(data);
    var bands=inputDefs.filter(function(d){return d.band&&!d.staticSoil&&d.band!=='Pixel_IGBP';}).map(function(d){return d.band;});
    sample(stack().select(bands).addBands(displaySoil()),pt,function(values,err){
      if(token!==_inspectorSessionId||!dataInspectorActive)return;
      data.loading=false;data.partial=!!err;
      if(values)Object.keys(values).forEach(function(k){data[k]=values[k];});
      renderInspector(data);
    });
  });
}
function renderInspector(data) {
  inspectorPanel.clear();
  var year = data.year, doy = data.doy, coords = data.coords;
  var _cd = new Date(year, 0, doy);

  var coordRow = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'0 0 4px 0'}});
  coordRow.add(ui.Label('📍', {fontSize:'12px', margin:'0 3px 0 0'}));
  coordRow.add(ui.Label('Lat '+coords.lat.toFixed(3)+'°  Lon '+coords.lon.toFixed(3)+'°', {fontSize:'11px', fontWeight:'bold', color:'#222', margin:'0'}));
  coordRow.add(ui.Label('🕐', {fontSize:'12px', margin:'0 3px 0 16px'}));
  coordRow.add(ui.Label(year+'  '+MONTHS_FULL[_cd.getMonth()]+'  '+_cd.getDate(), {fontSize:'11px', fontWeight:'bold', color:'#222', margin:'0'}));
  inspectorPanel.add(coordRow);

  var gppDecoded=data.GPP, uncDecoded=data.Uncertainty_Calibrated, modGppDecoded=data.MOD17;
  function fmtVal(v) { return (v !== null && v !== undefined) ? v.toFixed(3) + ' gC/m²/day' : 'N/A'; }
  function fmtColor(v, col) { return (v !== null && v !== undefined) ? col : '#aaa'; }
  function addRow(panel, label, value, color) {
    var row = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'1px 0'}});
    row.add(ui.Label(label, {fontSize:'11px', color:'#666', width:'140px', margin:'0'}));
    row.add(ui.Label(value, {fontSize:'11px', color:color || '#111', fontWeight:'bold', margin:'0'}));
    panel.add(row);
  }
  function addDiv(panel) { panel.add(ui.Label('', {backgroundColor:'#e0e0e0', width:'100%', height:'1px', margin:'3px 0', padding:'0'})); }

  addRow(inspectorPanel, 'PinFlux GPP',    fmtVal(gppDecoded),    fmtColor(gppDecoded,    '#1a6f3a'));
  addRow(inspectorPanel, 'MODIS GPP',        fmtVal(modGppDecoded), fmtColor(modGppDecoded, '#1a5fa8'));
  addRow(inspectorPanel, 'Calibrated uncertainty', fmtVal(uncDecoded),    fmtColor(uncDecoded,    '#b05c00'));
  if(data.climateTitle){
    var cv=data.climatology_value;
    addRow(inspectorPanel,data.climateTitle,typeof cv==='number'?cv.toFixed(3):'N/A',fmtColor(cv,'#00685e'));
  }
  addDiv(inspectorPanel);

  inspectorPanel.add(ui.Label('QC Flags:', {fontSize:'11px', color:'#444', fontWeight:'bold', margin:'2px 0 2px 0'}));
  if (data.QC_FLAGS !== null && data.QC_FLAGS !== undefined) {
    var qcInt = Math.round(data.QC_FLAGS);

    function makeQcCell(qb, qi) {
      var bv = (qi >> qb.bit) & 1;

      var bcolor = bv === 1 ? '#1a9850' : '#d73027';
      var cell = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'1px 0', padding:'0', width:'148px'}});
      cell.add(ui.Label('Bit'+qb.bit, {fontSize:'11px', color:'#888', width:'24px', margin:'0 2px 0 0'}));
      cell.add(ui.Label(String(bv), {fontSize:'11px', color:bcolor, fontWeight:'bold', width:'10px', margin:'0 2px 0 0'}));
      cell.add(ui.Label(qb.label.replace('Bit'+qb.bit+': ', ''), {fontSize:'11px', color:'#555', width:'108px', margin:'0'}));
      return cell;
    }
    for (var bi = 0; bi < QC_BITS.length; bi += 2) {
      var qrow = ui.Panel({layout:ui.Panel.Layout.flow('horizontal'), style:{margin:'0', padding:'0'}});
      qrow.add(makeQcCell(QC_BITS[bi], qcInt));
      if (bi + 1 < QC_BITS.length) qrow.add(makeQcCell(QC_BITS[bi+1], qcInt));
      inspectorPanel.add(qrow);
    }
  } else {
    inspectorPanel.add(ui.Label('N/A', {fontSize:'11px', color:'#aaa'}));
  }

  addDiv(inspectorPanel);
  inspectorPanel.add(ui.Label('Input Variables:', {fontSize:'11px', color:'#444', fontWeight:'bold', margin:'2px 0 2px 0'}));
  INPUT_VAR_DEFS.forEach(function(d, i) {
    if (!d.band || d.band==='Pixel_IGBP') return;
    if (data.loading) return;
    var ivRaw = data[d.band];
    var hasIv = (ivRaw !== null && ivRaw !== undefined);
    var ivStr = hasIv ? (d.max===1 ? String(ivRaw) : ivRaw.toFixed(3) + ' ' + d.unit) : 'N/A';
    addRow(inspectorPanel, d.label, ivStr, hasIv ? '#6a0dad' : '#aaa');
  });

  if (data.loading) inspectorPanel.add(hint('Loading remaining inputs…'));
  if (data.partial) inspectorPanel.add(hint('Some inputs could not be sampled.'));
  var igbpName = (data.Pixel_IGBP !== null && data.Pixel_IGBP !== undefined)
    ? (Math.round(data.Pixel_IGBP) + '. ' + (IGBP_NAMES[Math.round(data.Pixel_IGBP)] || 'Unknown'))
    : 'N/A';
  addRow(inspectorPanel, 'IGBP Class ('+Math.min(year,latestLC)+')', igbpName,
    (data.Pixel_IGBP !== null && data.Pixel_IGBP !== undefined) ? '#6a0dad' : '#aaa');
}

function _findNearestSite(lon, lat) {
  if (!_ecSitesCache || _ecSitesCache.length === 0) return null;
  var R = 6371000, rad = Math.PI / 180;
  var lat0 = lat * rad, lon0 = lon * rad;
  var bestSite = null, bestDist = Infinity;
  for (var i = 0; i < _ecSitesCache.length; i++) {
    var s = _ecSitesCache[i];
    if(eventOpen&&!eventInfo.counts[s.SITE_ID])continue;
    if (s.lat === null || s.lon === null || s.lat === undefined || s.lon === undefined) continue;
    var lat1 = s.lat * rad;
    var dLat = lat1 - lat0, dLon = (s.lon * rad) - lon0;
    var a = Math.sin(dLat/2)*Math.sin(dLat/2) + Math.cos(lat0)*Math.cos(lat1)*Math.sin(dLon/2)*Math.sin(dLon/2);
    var d = 2 * R * Math.asin(Math.min(1, Math.sqrt(a)));
    if (d < bestDist) { bestDist = d; bestSite = s; }
  }
  return bestSite ? {site: bestSite, dist_m: bestDist} : null;
}

// Catalogue coverage reflects the original inventory. The chart reports screened coverage separately.
function loadCatalogue(){
  if(_ecSitesCache||siteLoading)return;
  siteLoading=true;
  siteSelect.setPlaceholder('Loading sites…');
  towers.evaluate(function(fc,err){
    siteLoading=false;
    if(err||!fc||!fc.features||!fc.features.length){
      siteSelect.setPlaceholder('Reopen to retry');
      pendingClick=null;
      if(siteInspectorActive){
        inspectorPanel.clear();
        inspectorPanel.add(hint('Site list unavailable. Click on the map to retry.'));
      }
      return;
    }
    _ecSitesCache=fc.features.map(function(f){
      var s=f.properties;
      s.lon=Number(s.LON_deg);s.lat=Number(s.LAT_deg);
      codes[s.SITE_ID]=s;return s;
    });
    refreshSites();
    if(pendingClick&&siteInspectorActive)inspectSite(pendingClick);
  });
}
function inspectSite(coords){
  if(!siteInspectorActive)return;
  if(!_ecSitesCache){
    pendingClick=coords;inspectorPanel.clear();inspectorPanel.add(hint('Locating the nearest tower…'));
    loadCatalogue();return;
  }
  pendingClick=null;
  var hit=_findNearestSite(coords.lon,coords.lat);
  if(!hit||hit.dist_m>50000){
    selectedTower=null;selectedPoint=null;clearChart();clearEvents();siteSelect.setValue(null,false);
    startSiteDates();
    inspectorPanel.clear();inspectorPanel.add(hint(hit?
      'Nearest tower '+hit.site.SITE_ID+' is '+(hit.dist_m/1000).toFixed(1)+' km away. Click within 50 km.':'No EC sites available.'));
    return;
  }
  siteSelect.setValue(hit.site.SITE_ID,false);showStation(hit.site,hit.dist_m);
}
siteSelect.onChange(function(id){
  if(!siteInspectorActive||!id||!codes[id])return;
  var s=codes[id];
  theMap.setCenter(s.lon,s.lat,7);
  showStation(s,null);
});
function showStation(s,distance){
  clearChart();selectedTower=s;selectedPoint=ee.Geometry.Point([s.lon,s.lat]);
  inspectorPanel.clear();
  inspectorPanel.add(ui.Label('🌿 '+s.SITE_ID,{fontSize:'13px',fontWeight:'bold',color:'#1a3c2e',margin:'0 0 4px 0'}));
  function field(k,v,color){
    var line=ui.Panel({layout:ui.Panel.Layout.flow('horizontal'),style:{margin:'1px 0'}});
    line.add(ui.Label(k,{fontSize:'11px',color:'#666',width:'112px',margin:'0'}));
    line.add(ui.Label(String(v),{fontSize:'11px',fontWeight:'bold',color:color||'#222',margin:'0'}));
    inspectorPanel.add(line);
  }
  field('Lat / Lon',s.lat.toFixed(4)+'°, '+s.lon.toFixed(4)+'°');
  field('IGBP',(s.IGBP||'N/A')+(s.IGBP_Source?' ('+s.IGBP_Source+')':''),'#1a6f3a');
  field('Catalogue dates',(s.start_min||'?')+' → '+(s.start_max||'?'),'#1a5fa8');
  field('Records (8-day)',s.n_records==null?'N/A':s.n_records,'#b05c00');
  if(s.span_years!=null)field('Span (years)',Number(s.span_years).toFixed(1),'#6a0dad');
  if(s.qc_mean!=null)field('Mean QC',Number(s.qc_mean).toFixed(2),'#555');
  if(distance!=null)field('Click distance',(distance/1000).toFixed(1)+' km','#555');
  if(eventOpen)loadEventsAt(s.SITE_ID);else startSiteDates();
}

function iso(t){return new Date(t).toISOString().slice(0,10);}
function validDate(v){return /^\d{4}-\d{2}-\d{2}$/.test(v)&&isFinite(Date.parse(v))&&iso(Date.parse(v))===v;}
// Use explicit numeric columns only for sources with observations in the selected interval.
function validGpp(value){return typeof value==='number'&&isFinite(value)&&value>=0;}
function alignGpp(a,b,samples,observed){
  var mapByDay={},first=Date.parse(a),end=Date.parse(b),nMap=0,nTower=0,paired=0,rows=[];
  samples.forEach(function(f){
    var p=f.properties||{};if(validGpp(p.GPP))mapByDay[p.date]=p.GPP;
  });
  // Retain every calendar slot in the requested interval, including missing images.
  for(var year=+a.slice(0,4);year<=+b.slice(0,4);year++){
    for(var k=0;k<46;k++){
      var start=Date.UTC(year,0,1+8*k);
      if(start<first||start>=end)continue;
      var date=iso(start),g=mapByDay[date],v=observed[date],m=validGpp(g),t=validGpp(v);
      if(m)nMap++;if(t)nTower++;if(m&&t)paired++;
      rows.push([date,m?g:null,t?v:null]);
    }
  }
  return {start:a,end:b,rows:rows,nMap:nMap,nTower:nTower,paired:paired};
}
function siteChart(id,aligned,downloadable){
  if(!aligned.nMap&&!aligned.nTower)return emptyGppAxes(id,aligned.start,aligned.end);
  var cols=[{id:'date',label:'Period start',type:'string'}],colors=[],columns=[0];
  if(aligned.nMap){cols.push({id:'pinflux',label:'PinFlux',type:'number'});colors.push('#16834a');columns.push(1);}
  if(aligned.nTower){cols.push({id:'tower',label:'Flux tower',type:'number'});colors.push('#bf530b');columns.push(2);}
  var rows=aligned.rows.map(function(r){return {c:columns.map(function(i){return {v:r[i]};})};});
  var chart=ui.Chart({cols:cols,rows:rows}).setChartType('LineChart').setOptions({
    title:id+' · GPP',legend:{position:'top',alignment:'center',textStyle:{fontSize:11}},
    chartArea:{left:50,top:49,width:'80%',height:'51%'},colors:colors,
    hAxis:{slantedText:true,slantedTextAngle:35,showTextEvery:Math.max(1,Math.ceil(rows.length/5)),textStyle:{fontSize:10}},
    vAxis:{title:gppUnit,viewWindow:{min:0},textStyle:{fontSize:10}},
    pointSize:2.6,lineWidth:1.5,interpolateNulls:false,focusTarget:'category',
    series:aligned.nMap&&aligned.nTower?{1:{pointShape:'diamond',pointSize:4,lineWidth:1.4}}:{}
  }).setDownloadable(!!downloadable);
  chart.style().set('height','256px');
  return chart;
}

// The chart library requires a populated numeric series. Draw an empty frame without dummy values.
function emptyGppAxes(id,a,b){
  var frame=ui.Panel({style:{backgroundColor:'#ffffff',padding:'9px 10px',margin:'4px 0',stretch:'horizontal'}});
  function line(){return ui.Panel({layout:ui.Panel.Layout.flow('horizontal'),style:{margin:'0',padding:'0',stretch:'horizontal'}});}
  function strip(w,h,ink){
    var style={height:h,backgroundColor:ink,padding:'0',margin:'0'};
    if(w)style.width=w;else style.stretch='horizontal';
    return ui.Panel({style:style});
  }
  frame.add(ui.Label(id+' · GPP',{fontSize:'12px',fontWeight:'bold',color:'#263d38',margin:'0 0 6px 0'}));
  frame.add(ui.Label(gppUnit,{fontSize:'11px',color:'#4f605d',margin:'0 0 6px 0'}));
  var body=line(),ticks=ui.Panel({style:{width:'27px',padding:'0',margin:'0'}});
  var grid=ui.Panel({style:{padding:'0',margin:'6px 0 0 0',stretch:'horizontal'}});
  [15,10,5,0].forEach(function(n){
    ticks.add(ui.Label(String(n),{fontSize:'10px',margin:'0 6px 0 0',height:n?'40px':'14px',textAlign:'right',stretch:'horizontal',color:'#536465'}));
    grid.add(strip(null,'1px',n?'#dbe2e1':'#617374'));
    if(n)grid.add(strip(null,'39px','#ffffff'));
  });
  var axis=strip('1px','121px','#617374');axis.style().set('margin','6px 0 0 0');
  body.add(ticks);body.add(axis);body.add(grid);frame.add(body);
  var bounds=line();
  bounds.add(ui.Label(a,{fontSize:'10px',margin:'0 0 0 27px',color:'#536465'}));
  bounds.add(ui.Label(b+' (exclusive)',{fontSize:'10px',margin:'0',color:'#536465',textAlign:'right',stretch:'horizontal'}));
  frame.add(bounds);
  return frame;
}
function showEmptyGpp(id,aligned,failed){
  charts.add(emptyGppAxes(id,aligned.start,aligned.end));
  charts.add(hint(failed?'Data could not be loaded. Click Plot to retry.':'No data available for the selected date range.'));
}
function plotPixelSeries(fc,a,b){
  var token=seriesId;
  function finish(result,err){
    if(token!==seriesId||siteInspectorActive)return;
    charts.clear();
    var failed=!!err||!result||!Array.isArray(result.features);
    var pair=alignGpp(a,b,failed?[]:result.features,{});
    if(!pair.nMap){showEmptyGpp('Selected pixel',pair,failed);return;}
    charts.add(siteChart('Selected pixel',pair,true));
    csvFor(fc,'PinFlux_pixel');
  }
  if(!fc){finish({features:[]});return;}
  charts.add(hint('Loading PinFlux GPP…'));
  fc.evaluate(finish);
}

// Only read the selected station's screened eight-day GPP. Gaps stay empty.
var plotTable=ee.FeatureCollection('projects/globalecology-486921/assets/PinFlux_EC_GPP_8day_chart_261215');
var towerPlotCache={},earlierCatalogue=["ALICESPRINGSMULGA", "ALPINEPEATLAND", "BOYAGIN", "CALPERUMCHOWILLA", "CAPETRIBULATION", "CN-NMN", "COWBAY", "CUMBERLANDPLAIN", "DALYPASTURE", "DALYUNCLEARED", "DIGBYPLANTATION", "DRYRIVER", "EMERALD", "FLETCHERVIEW", "GATUMPASTURE", "GINGIN", "GREATWESTERNWOODLANDS", "HOWARDSPRINGS", "ID-PAB", "KH-KMP", "TH-KOG", "US-CAK", "US-SNE"];
var waitingForTower={};
function fetchTower(id,callback){
  if(towerPlotCache[id]){callback(towerPlotCache[id]);return;}
  if(waitingForTower[id]){waitingForTower[id].push(callback);return;}
  waitingForTower[id]=[callback];
  function done(result){
    var pending=waitingForTower[id];delete waitingForTower[id];
    pending.forEach(function(fn){fn(result);});
  }
  plotTable.filter(ee.Filter.eq('SITE_ID',id)).sort('date')
    .reduceColumns(ee.Reducer.toList(2),['date','Tower']).get('list').evaluate(function(pairs,err){
      if(err||!Array.isArray(pairs)){done(null);return;}
      var values={},keys=[];
      for(var i=0;i<pairs.length;i++){
        var pair=pairs[i],d=pair[0],value=pair[1];
        if(!validDate(d)||hasGpp(values[d])){done(null);return;}
        if(!validGpp(value))continue;
        values[d]=value;keys.push(d);
      }
      towerPlotCache[id]={values:values,keys:keys.sort()};
      done(towerPlotCache[id]);
    });
}
// The shared chart renderer handles missing periods, unavailable series and empty axes.
function renderSiteSeries(id,a,b,fc,obsData,pixelData,token){
  if(token!==seriesId||!siteInspectorActive||!selectedTower||selectedTower.SITE_ID!==id||eventOpen)return;
  charts.clear();
  var keys=obsData?obsData.keys:[],pair=alignGpp(a,b,pixelData||[],obsData?obsData.values:{});
  var empty=!pair.nMap&&!pair.nTower;
  if(empty)showEmptyGpp(id,pair,obsData===null||pixelData===null);
  if(!empty&&obsData===null)charts.add(hint('Tower data could not be loaded. Click Plot to retry.'));
  else if(!empty&&!keys.length)charts.add(hint('No eight-day tower GPP passed quality screening for this site.'));
  else if(keys.length){
    var first=keys[0],last=keys[keys.length-1];
    var span='Tower GPP · '+keys.length+' periods · '+first+' to '+last;
    charts.add(hint(span));
    if(!empty&&!pair.nTower)charts.add(hint('No tower GPP in the selected dates.'));
    var finish=iso(compositeEnd(Date.parse(last)));
    if(first!==a||finish!==b)charts.add(action('Plot full tower date range',function(){
      if(token!==seriesId)return;
      fromBox.setValue(first);toBox.setValue(finish);drawSiteDates();plotSeries();
    }));
  }
  if(empty)return;
  if(pixelData===null)charts.add(hint('PinFlux could not be loaded. Click Plot to retry.'));
  else if(!pair.nMap)charts.add(hint('No valid PinFlux values for this site and date range.'));
  charts.add(siteChart(id,pair));
  if(obsData!==null&&pixelData!==null){
    charts.add(hint('Eight-day periods · PinFlux '+pair.nMap+' · Flux tower '+pair.nTower+' · Paired '+pair.paired));
  }
  if(pair.nTower)charts.add(hint('Tower QC ≥ 0.90 · Gaps indicate missing values.'+(earlierCatalogue.indexOf(id)>=0?' Tower series from the earlier EC catalogue.':'')));
  if(fc&&pair.nMap)csvFor(fc,'PinFlux_pixel_'+id,'Download PinFlux pixel (CSV)');
}
function plotStation(id,pt,a,b){
  var token=seriesId,start=Date.parse(a),end=Date.parse(b),snap=cachedPixel(id);
  if(sitePick){sitePick='';drawSiteDates();}
  var fc=null,obsData,pixelData;
  charts.add(hint('Loading PinFlux and tower GPP at '+id+'…'));
  function ready(){
    if(obsData!==undefined&&pixelData!==undefined)renderSiteSeries(id,a,b,fc,obsData,pixelData,token);
  }
  if(dataReady&&dates.some(function(t){return t>=start&&t<end;})){
    fc=series(pt,a,b);
    if(snap){
      pixelData=Object.keys(snap.values).filter(function(d){return d>=a&&d<b;})
        .map(function(d){return {properties:{date:d,GPP:snap.values[d]}};});
    }else fc.evaluate(function(result,err){
      pixelData=err||!result||!result.features?null:result.features;ready();
    });
  }else pixelData=dataReady?[]:null;
  fetchTower(id,function(data){
    obsData=data;
    if(data&&token===seriesId&&!atTower){atTower=indexDates(data.values);drawSiteDates();}
    ready();
  });
}

function csvFor(fc,name,caption){
  lastSeries=fc;
  csvPanel.add(action(caption||'Download table (CSV)',function(){
    var token=seriesId;csvPanel.clear();csvPanel.add(hint('Preparing CSV…'));
    fc.getDownloadURL('csv',null,name,function(url,err){
      if(token!==seriesId||lastSeries!==fc)return;
      csvPanel.clear();csvPanel.add(err?hint('CSV unavailable. Plot again to retry.'):ui.Label({value:'Download CSV',targetUrl:url}));
    });
  }));
}
function plotSeries(){
  clearChart();var pt=selectedPoint,a=fromBox.getValue(),b=toBox.getValue();
  if(!pt){charts.add(hint(siteInspectorActive?'Select an EC tower first.':'Click a point on the map first.'));return;}
  if(!validDate(a)||!validDate(b)||a>=b){charts.add(hint('Choose an end date after the start date.'));return;}
  if(siteInspectorActive&&selectedTower){plotStation(selectedTower.SITE_ID,pt,a,b);return;}
  var canReadMap=dates.some(function(t){return t>=Date.parse(a)&&t<Date.parse(b);});
  plotPixelSeries(canReadMap?series(pt,a,b):null,a,b);
}
// Keep raster values separate from symbology. All files use the PinFlux sinusoidal grid.
function exportImage(image){
  var valid=image.mask().reduce(ee.Reducer.min()).gt(0).unmask(0,false).rename('VALID_MASK');
  return image.toFloat().unmask(-9999,false).addBands(valid.toFloat());
}
// 5. Export map
sidebar.add(ui.Panel({style:{margin:'4px 0 6px 0', border:'0.5px solid #ccc'}}));
sidebarHeading('5. Export map');
var rasterTools=ui.Panel({style:{margin:'0',padding:'0',stretch:'horizontal'}});
var rasterLink=ui.Panel(),drawing=false;
var draw=theMap.drawingTools();
draw.setLinked(false);
draw.setDrawModes(['rectangle']);
draw.setShown(false);
sidebar.add(rasterTools);
rasterTools.add(timeStamp);
rasterTools.add(hint('Draw a rectangle for the top layer. Large areas can be saved as one coarser file or as tiles on the original grid.'));
var regionButton=action('Draw export region',function(){
  if(drawing){finishDrawing();return;}
  resetRaster();
  draw.stop();
  draw.layers().reset([]);
  drawing=true;
  regionButton.setLabel('Cancel drawing');
  draw.setShown(true);
  draw.setShape('rectangle');
  draw.draw();
});
rasterTools.add(regionButton);
function finishDrawing(){
  drawing=false;
  draw.stop();
  draw.setShown(false);
  regionButton.setLabel('Draw export region');
}
function resetRaster(){
  exportId++;rasterLink.clear();timeStamp.setValue(currentImage?currentTitle+' · '+selectedDate:'Select a layer first.');
}
draw.onDraw(function(){finishDrawing();resetRaster();});
draw.onEdit(resetRaster);draw.onErase(function(){finishDrawing();resetRaster();});

// Two Float32 bands. Leave room below the request limits of 32 MB and 10,000 pixels per side.
function rasterPlan(info,edge){
  var t=info.grid.transform,ring=info.ring;
  if(!ring||!ring.length||!t||t[0]<=0||t[4]>=0||t[1]!==0||t[3]!==0)return null;
  var left=Infinity,right=-Infinity,top=Infinity,bottom=-Infinity;
  ring.forEach(function(pt){
    var col=(pt[0]-t[2])/t[0],line=(pt[1]-t[5])/t[4];
    left=Math.min(left,col);right=Math.max(right,col);top=Math.min(top,line);bottom=Math.max(bottom,line);
  });
  var x=Math.floor(left),y=Math.floor(top),w=Math.ceil(right)-x,h=Math.ceil(bottom)-y;
  if(!isFinite(w+h)||!(w>0&&h>0))return null;
  var budget=edge*edge,limit=9000;
  function fits(a,b){return a*b<=budget&&Math.max(a,b)<=limit;}
  var step=1;
  while(!fits(Math.ceil(w/step),Math.ceil(h/step)))step++;
  // Split evenly. Thin regions may still fit in one file.
  var cols=1,rows=1;
  while(!fits(Math.ceil(w/cols),Math.ceil(h/rows))){
    if(w/cols>=h/rows)cols++;else rows++;
  }
  function part(col,line,factor){
    var x0=Math.floor(col*w/cols),y0=Math.floor(line*h/rows);
    var width=factor>1?Math.ceil(w/factor):Math.floor((col+1)*w/cols)-x0;
    var height=factor>1?Math.ceil(h/factor):Math.floor((line+1)*h/rows)-y0;
    return {crs:info.grid.crs,crs_transform:[t[0]*factor,0,t[2]+(x+x0)*t[0],0,t[4]*factor,t[5]+(y+y0)*t[4]],
      dimensions:[width,height]};
  }
  return {width:w,height:h,cols:cols,rows:rows,step:step,spacing:t[0],
    whole:part(0,0,step),tile:function(col,line){return part(col,line,1);}};
}
function regionInfo(roi){
  // Strip the pixel transform before reading the region bounds in metres.
  var grid=production.grid,metres=ee.Projection(grid.crs());
  return ee.Dictionary({grid:grid,ring:roi.bounds(1,metres).coordinates().get(0)});
}
function regionImage(image,roi){
  return exportImage(image.clip(roi));
}
function rasterRequest(name,grid,tiled){
  return {name:name,crs:grid.crs,crs_transform:grid.crs_transform,dimensions:grid.dimensions,
    filePerBand:false,format:tiled?'ZIPPED_GEO_TIFF':'GEO_TIFF'};
}
function showRasterOptions(info,im,name,token,edge){
  var plan=rasterPlan(info,edge),sequence=0;
  rasterLink.clear();
  if(!plan){rasterLink.add(hint('The rectangle has no usable pixels. Draw another region.'));return;}
  var count=plan.rows*plan.cols,link=ui.Panel(),tileLink=ui.Panel();
  var nativeSize=Math.round(plan.spacing)+' m',wholeSize=Math.round(plan.whole.crs_transform[0])+' m';
  var summary=plan.width+' × '+plan.height+' pixels at '+nativeSize;
  rasterLink.add(ui.Label(summary,{fontWeight:'bold',fontSize:'12px',margin:'6px 0 2px 0'}));
  function prepare(grid,suffix,label,panel,tiled){
    if(token!==exportId)return;
    var seq=tiled?++sequence:0;
    panel.clear();panel.add(hint('Preparing link…'));
    function finish(url,err){
      if(token!==exportId||(tiled&&seq!==sequence))return;
      panel.clear();
      if(err||!url){panel.add(hint('Link unavailable. Retry or use smaller files.'));return;}
      panel.add(ui.Label({value:label,targetUrl:url,style:{fontSize:'13px',fontWeight:'bold',color:'#155d9b',margin:'4px 0 6px 0'}}));
    }
    try{im.getDownloadURL(rasterRequest(name+suffix,grid,tiled),finish);}
    catch(e){finish(null,e);}
  }
  if(count>1){
    rasterLink.add(hint('Whole region · '+plan.whole.dimensions.join(' × ')+' pixels. This file uses a coarser grid.'));
  }
  rasterLink.add(link);
  prepare(plan.whole,'_x'+plan.step,'Download whole region · '+wholeSize+' (GeoTIFF)',link,false);
  if(count>1){
    rasterLink.add(ui.Label('Original grid · '+count+' tiles at '+nativeSize,{fontSize:'12px',fontWeight:'bold',margin:'6px 0 2px 0'}));
    rasterLink.add(hint('Rows run north to south and columns west to east. Each ZIP contains one GeoTIFF. Tiles outside the rectangle contain no valid pixels.'));
    var tileId=0;
    function picker(n){
      var list=[];for(var i=1;i<=n;i++)list.push(String(i));
      return ui.Select({items:list,value:'1',onChange:function(){selectTile(false);}});
    }
    var rowPicker=picker(plan.rows),colPicker=picker(plan.cols);
    var next=action('Prepare next tile',function(){selectTile(true);});
    function selectTile(advance){
      if(token!==exportId)return;
      tileId=(Number(rowPicker.getValue())-1)*plan.cols+Number(colPicker.getValue())-1;
      if(advance&&tileId<count-1)tileId++;
      var line=Math.floor(tileId/plan.cols),col=tileId%plan.cols;
      rowPicker.setValue(String(line+1),false);colPicker.setValue(String(col+1),false);
      next.setDisabled(tileId===count-1);
      var code='R'+pad2(line+1)+'_C'+pad2(col+1);
      prepare(plan.tile(col,line),'_'+code,'Download '+code+' · '+(tileId+1)+' of '+count+' (ZIP)',tileLink,true);
    }
    rasterLink.add(row('Row (1–'+plan.rows+')',rowPicker));
    rasterLink.add(row('Column (1–'+plan.cols+')',colPicker));
    rasterLink.add(action('Prepare selected tile',function(){selectTile(false);}));
    rasterLink.add(tileLink);rasterLink.add(next);
    next.setDisabled(true);
  }
  rasterLink.add(hint('Band 1 contains data (−9999 for missing pixels). VALID_MASK is 1 for valid values, including zero, and 0 elsewhere.'));
  if(edge>512&&plan.width*plan.height>512*512){
    rasterLink.add(action('Use smaller files',function(){
      if(token!==exportId)return;
      showRasterOptions(info,im,name,++exportId,Math.max(512,Math.floor(edge/2)));
    }));
  }
}
function exportRegion(){
  resetRaster();var token=exportId;
  if(!draw.layers().length()||!currentImage||!activeMask.length){rasterLink.add(hint('Select a layer and land classes, then draw a rectangle.'));return;}
  var name='PinFlux_'+selectedDate.replace(/-/g,'')+'_'+currentTitle.replace(/[^a-z0-9]+/gi,'_').replace(/_+$/,'');
  rasterLink.add(hint('Checking region size…'));
  function failed(){
    if(token!==exportId)return;
    rasterLink.clear();rasterLink.add(hint('Could not read the region. Draw a new rectangle or retry.'));
  }
  try{
    var roi=ee.Geometry(draw.layers().get(draw.layers().length()-1).getEeObject()),im=regionImage(currentImage,roi);
    regionInfo(roi).evaluate(function(info,err){
      if(token!==exportId)return;
      if(err||!info||!info.grid){failed();return;}
      showRasterOptions(info,im,name,token,1800);
    });
  }catch(e){failed();}
}
rasterTools.add(action('Download selected layer (GeoTIFF)',exportRegion));
rasterTools.add(rasterLink);
theMap.onClick(function(coords){
  if(drawing||(!dataReady&&!siteInspectorActive))return;
  if(dataInspectorActive)inspectPoint(coords);
  else if(siteInspectorActive)inspectSite(coords);
});
// Discover the two sources independently. Empty or unreadable sources stay out of the map graph.
var calendarRun=0;
function readStarts(collection,done){
  collection.aggregate_array('system:time_start').evaluate(function(times,error){
    if(error||!Array.isArray(times)){done(null);return;}
    done(times.filter(function(t){
      if(typeof t!=='number'||!isFinite(t))return false;
      var y=new Date(t).getUTCFullYear();
      return y>=firstYear&&y<=nowUTC.getUTCFullYear()&&(t-Date.UTC(y,0,1))%691200000===0;
    }));
  });
}
function loadAvailableDates(){
  var id=++calendarRun,remaining=2,lists=[];
  retryDates.style().set('shown',false);
  if(!dataReady)tell('Checking image availability…');
  function complete(i,values){
    if(id!==calendarRun)return;
    lists[i]=values;remaining--;
    if(values&&values.length){
      var first=lists[0]||[],second=lists[1]||[],seen={},all=[];
      first.concat(second).forEach(function(t){if(!seen[t]){seen[t]=true;all.push(t);}});
      var active=first.length&&second.length?
        ee.ImageCollection(ee.Join.inverted().apply(older,newer,
            ee.Filter.equals({leftField:'system:time_start',rightField:'system:time_start'}))).merge(newer):(first.length?older:newer);
      product=ee.ImageCollection(active.distinct(['system:time_start'])).sort('system:time_start');
      dates=all.sort(function(a,b){return a-b;});available={};
      dates.forEach(function(t){
        var d=new Date(t),y=d.getUTCFullYear(),p=1+(t-Date.UTC(y,0,1))/691200000;
        if(!available[y])available[y]={};
        available[y][p]=d.toISOString().slice(0,10);
      });
      if(!pickedDate||!available[currentYear]||!available[currentYear][currentPeriod]){
        currentYear=new Date(dates[dates.length-1]).getUTCFullYear();
        currentPeriod=0;
      }
      dataReady=true;chooseYear(currentYear);
    }
    if(!remaining){
      var partial=lists[0]===null||lists[1]===null;
      if(!dataReady){
        paintTime();tell(partial?'GPP data unavailable. Check App access or retry.':'No dated GPP images are available.',true);
      }
      retryDates.style().set('shown',partial||!dataReady);
      if(siteInspectorActive&&selectedTower&&!eventOpen)startSiteDates();
    }
  }
  readStarts(archiveSource,function(a){complete(0,a);});
  readStarts(releaseSource,function(b){complete(1,b);});
}
updateMapCursor();readMask();loadAvailableDates();
