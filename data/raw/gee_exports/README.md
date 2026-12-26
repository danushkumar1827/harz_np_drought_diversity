# GEE exports

Copy the files exported from Google Earth Engine (Google Drive folder `Harz_drought`) into this folder, keeping their names:

| File | From script |
|---|---|
| `HarzNP_NDMI_z_2018_2021_100m_v2.tif` | `gee/01_ndmi_zscores_offset.js` |
| `HarzNP_z_all_years_v2.csv` | `gee/01_ndmi_zscores_offset.js` |
| `HarzNP_offset_L7_L8.csv` | `gee/01_ndmi_zscores_offset.js` |
| `HarzNP_baseline_years_v2.csv` | `gee/01_ndmi_zscores_offset.js` |
| `HarzNP_diversity_2017_1km_v2.csv` | `gee/02_diversity_2017.js` |
| `HarzNP_parkwide_bands_2017.csv` | `gee/02_diversity_2017.js` |
| `HarzNP_broadleaf_2017_1km_v2.csv` | `gee/03_broadleaf_phenology_2017.js` |
| `HarzNP_dNDVI_histogram_2017.csv` | `gee/03_broadleaf_phenology_2017.js` |
| `HarzNP_dNDVI_2017_20m.tif` | `gee/03_broadleaf_phenology_2017.js` |
| `HarzNP_topography_1km.csv` | `gee/04_topography.js` |

GeoTIFF values are stored as integers ×100 (z-scores, dNDVI). In `HarzNP_NDMI_z_2018_2021_100m_v2.tif`, masked pixels are 0; in `HarzNP_dNDVI_2017_20m.tif`, no data is −32768.

Do not put outputs from the first, uncorrected step 1 run here (files without `_v2`); they are superseded.
