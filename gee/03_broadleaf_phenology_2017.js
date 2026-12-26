// ===== Step 2b: Harz NP – broadleaf share from Sentinel-2 phenology (pre-drought) =====
// Outputs (copy to data/raw/gee_exports/): HarzNP_broadleaf_2017_1km_v2.csv,
//   HarzNP_dNDVI_histogram_2017.csv, HarzNP_dNDVI_2017_20m.tif

var GRID = 1000;

// --- Study area (replace with your own asset paths) ---
var npNI  = ee.FeatureCollection('projects/ee-danushkumar1827/assets/harz_NS');
var npSAH = ee.FeatureCollection('projects/ee-danushkumar1827/assets/Harz_SAH');
var region = npNI.merge(npSAH).union(10).geometry();
Map.centerObject(region, 11);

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

// --- Sentinel-2 NDVI (vegetation/bare only: no cloud, shadow, snow) ---
function s2ndvi(start, end) {
  return ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
    .filterBounds(region).filterDate(start, end)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 60))
    .map(function (img) {
      var scl = img.select('SCL');
      return img.normalizedDifference(['B8', 'B4']).rename('NDVI').toFloat()
                .updateMask(scl.eq(4).or(scl.eq(5)));
    });
}
var leafOn  = s2ndvi('2017-06-01', '2017-09-01');
var leafOff = s2ndvi('2017-04-01', '2017-05-01')
  .merge(s2ndvi('2017-10-25', '2017-12-01'))
  .merge(s2ndvi('2018-04-01', '2018-05-01'));

var nOff  = leafOff.count().rename('n_leafoff');
var dNDVI = leafOn.median().subtract(leafOff.median()).rename('dNDVI')
                  .updateMask(nOff.gte(1));

var bl = ee.Image.cat(
  dNDVI.gt(0.15).rename('bl_015'),
  dNDVI.gt(0.20).rename('bl_020'),
  dNDVI.gt(0.25).rename('bl_025')).toFloat();
var stack = ee.Image.cat(dNDVI, bl, nOff.toFloat()).updateMask(stableForest).clip(region);

// --- Per-cell statistics ---
var cellStats = stack.reduceRegions({
  collection: cells, reducer: ee.Reducer.mean(), scale: 10, tileScale: 8
}).map(function (f) {
  return f.set('n_leafon_scenes', leafOn.size(), 'n_leafoff_scenes', leafOff.size());
});

// --- Pixel histogram of dNDVI (to choose the threshold) ---
var hist = dNDVI.updateMask(stableForest).reduceRegion({
  reducer: ee.Reducer.fixedHistogram(-0.2, 0.6, 80),
  geometry: region, scale: 10, maxPixels: 1e10, tileScale: 4});

// --- Exports ---
Export.table.toDrive({collection: cellStats, description: 'HarzNP_broadleaf_2017_1km_v2',
                      folder: 'Harz_drought', fileFormat: 'CSV'});
Export.table.toDrive({
  collection: ee.FeatureCollection([ee.Feature(null,
    {hist: ee.Array(hist.get('dNDVI')).toList()})]),
  description: 'HarzNP_dNDVI_histogram_2017', folder: 'Harz_drought', fileFormat: 'CSV'});
Export.image.toDrive({
  image: dNDVI.updateMask(stableForest).multiply(100).round()
              .unmask(-32768).clip(region).toInt16(),
  description: 'HarzNP_dNDVI_2017_20m', folder: 'Harz_drought',
  region: region.bounds(), scale: 20, crs: 'EPSG:25832', maxPixels: 1e10,
  formatOptions: {cloudOptimized: true, noData: -32768}});
