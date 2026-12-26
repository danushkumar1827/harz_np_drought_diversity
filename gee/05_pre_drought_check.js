// ===== Step 5: Harz NP – pre-drought condition check (median z 2013–2017 per 1 km cell) =====
// Question: were cells with high 2017 spectral heterogeneity already below normal before 2018?
// Same NDMI processing as gee/01_ndmi_zscores_offset.js and same grid as gee/02_diversity_2017.js.
// Output (copy to data/raw/gee_exports/): HarzNP_pre_drought_z_1km.csv
// Note: 2013–2017 are inside the 2000–2017 baseline, so these are in-sample anomalies.

var GRID = 1000;
var MIN_OBS = 2;
var STRONG = -1.5;

// --- Study area: park shapefiles reprojected to EPSG:25832 and uploaded as assets (replace with your own asset paths) ---
var npNI  = ee.FeatureCollection('projects/ee-danushkumar1827/assets/harz_NS');
var npSAH = ee.FeatureCollection('projects/ee-danushkumar1827/assets/Harz_SAH');
var region = npNI.merge(npSAH).union(10).geometry();

// --- Stable forest ---
var clc = ee.Image('COPERNICUS/CORINE/V20/100m/2012').select('landcover');
var forest = clc.eq(311).or(clc.eq(312)).or(clc.eq(313));
var lossyear = ee.Image('UMD/hansen/global_forest_change_2023_v1_11').select('lossyear');
var stableForest = forest.and(lossyear.gt(0).and(lossyear.lte(17)).not())
                         .selfMask().clip(region);

// --- Grid (identical to step 2) ---
var grid = region.coveringGrid(ee.Projection('EPSG:25832').atScale(GRID));
var inPark = ee.Image.constant(1).clip(region);
var fracImg = ee.Image.cat(
  stableForest.unmask(0).updateMask(inPark).rename('forest_frac'),
  inPark.unmask(0).rename('park_frac'));
var cells = fracImg.reduceRegions({collection: grid, reducer: ee.Reducer.mean(),
                                   scale: 30, tileScale: 4})
  .filter(ee.Filter.gte('park_frac', 0.3))
  .filter(ee.Filter.gte('forest_frac', 0.5))
  .map(function (f) { return f.set('cell_id', f.id()); });

// --- NDMI processing (identical to step 1c) ---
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
function prepL57raw(img) {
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

var empty = ee.Image.constant(0).toFloat().rename('NDMI').updateMask(0);
var annual = ee.ImageCollection.fromImages(ee.List.sequence(2000, 2021).map(function (y) {
  y = ee.Number(y);
  var start = ee.Date.fromYMD(y, 6, 1);
  var scenes = ndmiCol.filterDate(start, start.advance(3, 'month'));
  var col = scenes.merge(ee.ImageCollection([empty]));
  var med = col.median().toFloat().rename('NDMI');
  var n = col.count().rename('NDMI');
  return med.updateMask(n.gte(MIN_OBS)).clip(region)
            .set('year', y).set('system:time_start', start.millis());
}));

var base = annual.filter(ee.Filter.rangeContains('year', 2000, 2017));
var baseMean = base.mean();
var baseSD = base.reduce(ee.Reducer.stdDev()).max(0.02);
var baseN = base.count();

var zPre = ee.ImageCollection(annual.filter(ee.Filter.rangeContains('year', 2013, 2017))
  .map(function (img) {
    return img.subtract(baseMean).divide(baseSD).toFloat().rename('z')
              .updateMask(baseN.gte(8)).updateMask(stableForest);
  })).toBands().rename(['z2013', 'z2014', 'z2015', 'z2016', 'z2017']);

var strongPre = zPre.lte(STRONG).toFloat()
  .rename(['s2013', 's2014', 's2015', 's2016', 's2017']);

// --- Per-cell statistics: median z per year, then share of pixels with z <= -1.5 ---
var withZ = zPre.reduceRegions({collection: cells, reducer: ee.Reducer.median(),
                                scale: 30, tileScale: 8});
var withBoth = strongPre.reduceRegions({collection: withZ, reducer: ee.Reducer.mean(),
                                       scale: 30, tileScale: 8});

Export.table.toDrive({
  collection: withBoth, description: 'HarzNP_pre_drought_z_1km',
  folder: 'Harz_drought', fileFormat: 'CSV',
  selectors: ['cell_id', 'z2013', 'z2014', 'z2015', 'z2016', 'z2017',
              's2013', 's2014', 's2015', 's2016', 's2017']});
