// ===== Step 3a: Harz NP – topography per 1 km cell (same grid as step 2) =====
// Output (copy to data/raw/gee_exports/): HarzNP_topography_1km.csv

var GRID = 1000;

// --- Study area (replace with your own asset paths) ---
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

// --- Topography (SRTM 30 m) over stable forest ---
var dem = ee.Image('USGS/SRTMGL1_003');
var topo = ee.Image.cat(
  dem.rename('elev'),
  ee.Terrain.slope(dem).rename('slope'),
  ee.Terrain.aspect(dem).multiply(Math.PI / 180).cos().rename('northness')
).updateMask(stableForest);

var topoCells = topo.reduceRegions({collection: cells, reducer: ee.Reducer.mean(),
                                    scale: 30, tileScale: 4});

Export.table.toDrive({
  collection: topoCells, description: 'HarzNP_topography_1km',
  folder: 'Harz_drought', fileFormat: 'CSV',
  selectors: ['cell_id', 'elev', 'slope', 'northness', 'forest_frac']});
