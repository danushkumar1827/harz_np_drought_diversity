// ===== Step 1c: Harz NP – Landsat summer NDMI z-scores with L7/L8 offset correction =====
// Outputs (Google Drive folder 'Harz_drought'), copy them to data/raw/gee_exports/:
//   HarzNP_offset_L7_L8.csv, HarzNP_z_all_years_v2.csv, HarzNP_baseline_years_v2.csv,
//   HarzNP_NDMI_z_2018_2021_100m_v2.tif
// Note: in the v2 GeoTIFF, masked pixels are written as 0 (see python/config.py ZERO_IS_NODATA).

// --- Study area (replace with your own asset paths) ---
var npNI  = ee.FeatureCollection('projects/ee-danushkumar1827/assets/harz_NS');
var npSAH = ee.FeatureCollection('projects/ee-danushkumar1827/assets/Harz_SAH');
var np = npNI.merge(npSAH);
var region = np.union(10).geometry();
Map.centerObject(np, 11);
Map.addLayer(np, {color: 'black'}, 'Harz NP');

var EXPORT_SCALE = 100;
var MIN_OBS = 2;   // minimum clear observations per pixel per summer

// --- Stable forest: CORINE 2012 forest, no Hansen loss before 2018 ---
var clc = ee.Image('COPERNICUS/CORINE/V20/100m/2012').select('landcover');
var forest = clc.eq(311).or(clc.eq(312)).or(clc.eq(313));
var lossyear = ee.Image('UMD/hansen/global_forest_change_2023_v1_11').select('lossyear');
var stableForest = forest.and(lossyear.gt(0).and(lossyear.lte(17)).not())
                         .selfMask().clip(region);

// --- Masks and scaling ---
function qaMask(img) {
  var qa = img.select('QA_PIXEL');
  return qa.bitwiseAnd(1 << 1).eq(0)
    .and(qa.bitwiseAnd(1 << 3).eq(0))
    .and(qa.bitwiseAnd(1 << 4).eq(0))
    .and(qa.bitwiseAnd(1 << 5).eq(0));
}
function toNDMI(sr, img) {
  var valid = sr.gt(0).and(sr.lt(1)).reduce(ee.Reducer.min());
  var ndmi = sr.normalizedDifference(['NIR', 'SWIR1']).toFloat().rename('NDMI');
  return ee.Image(ndmi.updateMask(qaMask(img)).updateMask(valid)
                      .copyProperties(img, ['system:time_start']));
}
function prepL57raw(img) {   // TM/ETM+ harmonised to OLI (Roy et al. 2016, OLS)
  var sr = img.select(['SR_B4', 'SR_B5'], ['NIR', 'SWIR1']).multiply(0.0000275).add(-0.2);
  return toNDMI(sr.multiply([0.8462, 0.8937]).add([0.0412, 0.0254]), img);
}
function prepL89(img) {
  var sr = img.select(['SR_B5', 'SR_B6'], ['NIR', 'SWIR1']).multiply(0.0000275).add(-0.2);
  return toNDMI(sr, img);
}
function summer(id, start, end) {
  return ee.ImageCollection(id)
    .filterBounds(region)
    .filterDate(start, end)
    .filter(ee.Filter.calendarRange(6, 8, 'month'))
    .filter(ee.Filter.lt('CLOUD_COVER', 80));
}

// --- Empirical L7 -> L8 offset from overlapping summers 2013–2017 (stable forest) ---
var ovL7 = summer('LANDSAT/LE07/C02/T1_L2', '2013-01-01', '2018-01-01').map(prepL57raw).median();
var ovL8 = summer('LANDSAT/LC08/C02/T1_L2', '2013-01-01', '2018-01-01').map(prepL89).median();
var offset = ee.Number(ovL8.subtract(ovL7).updateMask(stableForest).reduceRegion({
  reducer: ee.Reducer.median(), geometry: region, scale: 30,
  maxPixels: 1e10, tileScale: 4}).get('NDMI'));

function prepL57(img) {
  return ee.Image(prepL57raw(img).add(offset).toFloat().rename('NDMI')
                  .copyProperties(img, ['system:time_start']));
}

var ndmiCol = summer('LANDSAT/LT05/C02/T1_L2', '2000-01-01', '2012-01-01').map(prepL57)
  .merge(summer('LANDSAT/LE07/C02/T1_L2', '2000-01-01', '2018-01-01').map(prepL57))
  .merge(summer('LANDSAT/LC08/C02/T1_L2', '2013-01-01', '2022-01-01').map(prepL89))
  .merge(summer('LANDSAT/LC09/C02/T1_L2', '2021-01-01', '2022-01-01').map(prepL89));

// --- Annual summer composites 2000–2021 ---
var empty = ee.Image.constant(0).toFloat().rename('NDMI').updateMask(0);
var annual = ee.ImageCollection.fromImages(ee.List.sequence(2000, 2021).map(function (y) {
  y = ee.Number(y);
  var start = ee.Date.fromYMD(y, 6, 1);
  var scenes = ndmiCol.filterDate(start, start.advance(3, 'month'));
  var col = scenes.merge(ee.ImageCollection([empty]));
  var med = col.median().toFloat().rename('NDMI');
  var n = col.count().rename('NDMI');
  return med.updateMask(n.gte(MIN_OBS)).clip(region)
            .set('year', y).set('n_scenes', scenes.size())
            .set('system:time_start', start.millis());
}));

// --- Baseline 2000–2017 ---
var base = annual.filter(ee.Filter.rangeContains('year', 2000, 2017));
var baseMean = base.mean();
var baseSD = base.reduce(ee.Reducer.stdDev()).max(0.02);
var baseN = base.count().rename('baseYears');

// --- z for every year 2000–2021 ---
var zAll = annual.map(function (img) {
  return img.subtract(baseMean).divide(baseSD).toFloat().rename('z')
            .updateMask(baseN.gte(8)).updateMask(stableForest)
            .copyProperties(img, ['year', 'n_scenes', 'system:time_start']);
});
var zCol = zAll.filter(ee.Filter.rangeContains('year', 2018, 2021));
var zStack = ee.ImageCollection(zCol).toBands()
               .rename(['z2018', 'z2019', 'z2020', 'z2021']);
var minZ = zStack.select(['z2018', 'z2019']).reduce(ee.Reducer.min()).rename('minZ_2018_19');

// --- CSV A: offset used ---
var offsetTable = ee.FeatureCollection([ee.Feature(null, {L7_to_L8_NDMI_offset: offset})]);

// --- CSV B: z statistics for every year ---
var zAllStats = ee.FeatureCollection(zAll.map(function (img) {
  var z = ee.Image(img).select('z');
  var s = z.reduceRegion({
    reducer: ee.Reducer.median()
      .combine(ee.Reducer.mean(), '', true)
      .combine(ee.Reducer.percentile([5, 95]), '', true)
      .combine(ee.Reducer.count(), '', true),
    geometry: region, scale: 30, maxPixels: 1e10, tileScale: 4});
  var strong = z.lte(-1.5).reduceRegion({
    reducer: ee.Reducer.mean(), geometry: region, scale: 30,
    maxPixels: 1e10, tileScale: 4}).get('z');
  return ee.Feature(null, s).set('year', img.get('year'))
           .set('n_scenes', img.get('n_scenes')).set('share_z_le_m1p5', strong);
}));

// --- CSV C: baseline years over stable forest ---
var baseStats = ee.FeatureCollection([ee.Feature(null,
  baseN.updateMask(stableForest).reduceRegion({
    reducer: ee.Reducer.percentile([5, 50, 95]).combine(ee.Reducer.count(), '', true),
    geometry: region, scale: 30, maxPixels: 1e10, tileScale: 4}))]);

// --- Exports ---
Export.table.toDrive({collection: offsetTable, description: 'HarzNP_offset_L7_L8',
                      folder: 'Harz_drought', fileFormat: 'CSV'});
Export.table.toDrive({collection: zAllStats, description: 'HarzNP_z_all_years_v2',
                      folder: 'Harz_drought', fileFormat: 'CSV'});
Export.table.toDrive({collection: baseStats, description: 'HarzNP_baseline_years_v2',
                      folder: 'Harz_drought', fileFormat: 'CSV'});

// GeoTIFF: z x 100 as Int16 at 100 m (masked pixels are written as 0)
var exportImg = zStack.addBands(minZ).multiply(100).round().toInt16()
                      .addBands(baseN.updateMask(stableForest).toInt16());
Export.image.toDrive({
  image: exportImg,
  description: 'HarzNP_NDMI_z_2018_2021_100m_v2', folder: 'Harz_drought',
  region: region.bounds(), scale: EXPORT_SCALE, crs: 'EPSG:25832', maxPixels: 1e10});
