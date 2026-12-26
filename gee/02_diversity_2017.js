// ===== Step 2: Harz NP – pre-drought diversity layers per 1 km cell =====
// Outputs (copy to data/raw/gee_exports/): HarzNP_diversity_2017_1km_v2.csv,
//   HarzNP_parkwide_bands_2017.csv (optional: HarzNP_grid_2017_1km_v2.geojson)
// Note: 'park_frac' is always 1 because unmask() keeps the clipped footprint;
//       'forest_frac' is therefore the stable-forest share of the in-park part of each cell.

var YEAR = 2017;
var GRID = 1000;

// --- Study area (replace with your own asset paths) ---
var npNI  = ee.FeatureCollection('projects/ee-danushkumar1827/assets/harz_NS');
var npSAH = ee.FeatureCollection('projects/ee-danushkumar1827/assets/Harz_SAH');
var region = npNI.merge(npSAH).union(10).geometry();
Map.centerObject(region, 11);
Map.addLayer(region, {color: 'black'}, 'Harz NP');

// --- Stable forest ---
var clc = ee.Image('COPERNICUS/CORINE/V20/100m/2012').select('landcover');
var forest = clc.eq(311).or(clc.eq(312)).or(clc.eq(313));
var lossyear = ee.Image('UMD/hansen/global_forest_change_2023_v1_11').select('lossyear');
var stableForest = forest.and(lossyear.gt(0).and(lossyear.lte(17)).not())
                         .selfMask().clip(region);

// --- Grid: keep cells with >= 50% stable forest ---
var grid = region.coveringGrid(ee.Projection('EPSG:25832').atScale(GRID));
var inPark = ee.Image.constant(1).clip(region);
var fracImg = ee.Image.cat(
  stableForest.unmask(0).updateMask(inPark).rename('forest_frac'),
  inPark.unmask(0).rename('park_frac'));
var cells = fracImg.reduceRegions({collection: grid, reducer: ee.Reducer.mean(),
                                   scale: 30, tileScale: 4})
  .filter(ee.Filter.gte('park_frac', 0.3))
  .filter(ee.Filter.gte('forest_frac', 0.5))
  .map(function (f) {
    var c = f.geometry().centroid(1).transform('EPSG:25832', 1).coordinates();
    return f.set({cell_id: f.id(), x: c.get(0), y: c.get(1)});
  });

// --- Sentinel-2 summer composite ---
var bands = ['B2', 'B3', 'B4', 'B5', 'B6', 'B7', 'B8', 'B8A', 'B11', 'B12'];
var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(region)
  .filterDate(YEAR + '-06-01', YEAR + '-09-01')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 60))
  .map(function (img) {
    var scl = img.select('SCL');
    return img.select(bands).updateMask(scl.eq(4).or(scl.eq(5)))
              .copyProperties(img, ['system:time_start']);
  });
var comp = s2.median().clip(region);
var ndvi = comp.normalizedDifference(['B8', 'B4']).rename('NDVI');
var glcm = comp.select('B8').toInt32().glcmTexture({size: 2})
               .select(['B8_contrast', 'B8_var']);

var stack = ee.Image.cat(ndvi, comp.select(bands).toFloat(), glcm.toFloat())
              .updateMask(stableForest);

// --- Per-cell statistics ---
var cellStats = stack.reduceRegions({
  collection: cells,
  reducer: ee.Reducer.mean().combine(ee.Reducer.stdDev(), '', true),
  scale: 10, tileScale: 8
}).map(function (f) { return f.set('n_s2_scenes', s2.size(), 'year', YEAR); });

// --- Park-wide band statistics ---
var parkSD = ee.FeatureCollection([ee.Feature(null,
  comp.select(bands).updateMask(stableForest).reduceRegion({
    reducer: ee.Reducer.mean().combine(ee.Reducer.stdDev(), '', true),
    geometry: region, scale: 20, maxPixels: 1e10, tileScale: 4}))
  .set('n_s2_scenes', s2.size(), 'year', YEAR)]);

// --- Exports ---
Export.table.toDrive({collection: cellStats,
  description: 'HarzNP_diversity_' + YEAR + '_1km_v2', folder: 'Harz_drought', fileFormat: 'CSV'});
Export.table.toDrive({
  collection: cellStats.map(function (f) { return f.setGeometry(f.geometry().transform('EPSG:4326', 1)); }),
  description: 'HarzNP_grid_' + YEAR + '_1km_v2', folder: 'Harz_drought', fileFormat: 'GeoJSON'});
Export.table.toDrive({collection: parkSD,
  description: 'HarzNP_parkwide_bands_' + YEAR, folder: 'Harz_drought', fileFormat: 'CSV'});
