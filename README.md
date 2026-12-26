# Forest diversity and the 2018–2021 drought in Harz National Park

[!\[DOI](https://zenodo.org/badge/github/1512721702.svg)](https://doi.org/10.5281/zenodo.25661609)

Project by Danush Raghu.

**Question:** did forest stands in Harz National Park (Germany) that were more diverse before the drought (2017) show a smaller or later decline in canopy moisture during 2018–2021 than less diverse stands?

Diversity is measured with remote-sensing proxies from Sentinel-2 (spectral heterogeneity, NIR texture and a leaf-type signal from phenology). Drought impact is measured as Landsat summer NDMI anomalies (z-scores against 2000–2017) on stable forest.

📄 **Report:** [`docs/Raghu\_Harz\_NP\_Drought\_Diversity\_Report.pdf`](docs/Raghu_Harz_NP_Drought_Diversity_Report.pdf)

\---

## Main results

||2018|2019|2020|2021\*|
|-|-|-|-|-|
|Stable forest with a strong decline (z ≤ −1.5), 30 m|36%|52%|86%|94%|

\* 2021 covers only about 55% of the stable forest and is not used in the models.

* **No evidence that pre-drought diversity buffered the drought.** None of the three proxies was linked to a consistently smaller or later decline (144 cells of 1 km, weighted regression with block-clustered standard errors).
* **Spectral heterogeneity (NDVI CV) was linked to a stronger and earlier decline** in every year (−0.74, −1.53 and −1.93 z per SD in 2018, 2019 and 2020; p < 0.001), in all five model versions.
* **Part of that heterogeneity was early damage:** NDVI CV in 2017 was strongly related to the share of strong decline already present in 2016–2017 (ρ = 0.73). With the pre-drought state as a control the effect became smaller in 2018 (−0.46 to −0.55) but stayed significant in all years.
* **Broadleaf-rich cells reacted earlier** (stronger decline in 2018 and 2019, earlier onset) but did not differ in 2020.
* **NIR texture and the leaf-type proxy are closely related** (ρ = 0.76), so their effects cannot be separated with these data.
* **Space-time events:** the impact grew from 159 scattered patches in 2018 to 60 patches in 2020, when the largest patch covered half of the strongly affected forest; 50 of 57 space-time events had already begun in 2018. The pattern held for thresholds of −2 and −3.

Model fit (R²) of the main models: 0.48 (2018), 0.45 (2019), 0.37 (2020), 0.41 (onset year). Residual spatial autocorrelation remained (Moran's I 0.13–0.25).

## Study area

Harz National Park, both parts (Lower Saxony, 158 km², and Saxony-Anhalt, 89 km²), analysed on a 1 km grid (ETRS89 / UTM zone 32N, EPSG:25832). Only **stable forest** is used: CORINE 2012 forest classes (311, 312, 313) without Hansen Global Forest Change canopy loss before 2018 (218,318 Landsat pixels, about 196 km²).

## Workflow

|Step|Script|What it does|Main outputs|
|-|-|-|-|
|1|`gee/01\_ndmi\_zscores\_offset.js`|Landsat 5/7/8/9 summer (June–August) median NDMI 2000–2021; TM/ETM+ harmonised to OLI (Roy et al., 2016) plus an empirical Landsat 7 → 8 offset from the overlapping summers 2013–2017; per-pixel z-scores against the 2000–2017 baseline|`HarzNP\_NDMI\_z\_2018\_2021\_100m\_v2.tif`, `HarzNP\_z\_all\_years\_v2.csv`, `HarzNP\_offset\_L7\_L8.csv`, `HarzNP\_baseline\_years\_v2.csv`|
|2|`gee/02\_diversity\_2017.js`|Pre-drought (summer 2017) Sentinel-2 spectral diversity (NDVI coefficient of variation, band spread) and NIR texture (GLCM) per 1 km cell|`HarzNP\_diversity\_2017\_1km\_v2.csv`, `HarzNP\_parkwide\_bands\_2017.csv`|
|2b|`gee/03\_broadleaf\_phenology\_2017.js`|Leaf-type proxy from Sentinel-2 phenology: summer NDVI minus leaf-off NDVI (April / late October–November, 2017–2018); broadleaf share at three thresholds|`HarzNP\_broadleaf\_2017\_1km\_v2.csv`, `HarzNP\_dNDVI\_histogram\_2017.csv`, `HarzNP\_dNDVI\_2017\_20m.tif`|
|3a|`gee/04\_topography.js`|Elevation, slope and northness (SRTM) per cell|`HarzNP\_topography\_1km.csv`|
|3b|`python/01\_build\_cell\_table.py`|Per-cell impact metrics from the GeoTIFF (median z per year, share strongly below normal, onset year, 2021 coverage), joined with steps 2, 2b and 3a; in-park area and natural-dynamics zone share from the park shapefiles|`data/processed/HarzNP\_cells.csv`|
|4|`python/02\_analysis.py`|Weighted regression of impact (median z 2018/2019/2020, onset year) on pre-drought diversity (leaf-type dNDVI, NDVI CV, NIR texture) with topography, forest-fraction and zone controls; standardised predictors; SE clustered by 5 km blocks; Moran's I of residuals; sensitivity runs (broadleaf share, no texture, unweighted, spatial trend)|`results/tables/`, `results/figures/fig1`–`fig4`|
|5|`gee/05\_pre\_drought\_check.js`, `python/03\_pre\_drought\_check.py`|Pre-drought condition check: median z and share z ≤ −1.5 per cell for 2013–2017 (in-sample, inside the baseline); tests whether high-heterogeneity cells were already below normal and refits the main model with pre-drought condition as a control|`HarzNP\_pre\_drought\_z\_1km.csv`, `results/tables/pre\_drought\_\*.csv`, `results/figures/fig5\_pre\_drought.png`|
|6|`python/04\_maps.py`|Maps: study area (overview with federal states, park with stable forest), pixel z-scores 2018–2021, onset year, leaf-type proxy, cell maps of pre- vs post-drought condition, diversity proxies and share strongly below normal|`results/figures/maps/map1`–`map7`|
|7|`python/05\_event\_detection.py`|Space-time impact events: connected-component labelling of strong declines (z ≤ −1.5) across space and summers 2018–2020; size, duration and start year per event; patches per summer; sensitivity to threshold (−1.5, −2, −3) and connectivity. Local files only (no GEE)|`results/tables/events\_\*.csv`, `data/processed/HarzNP\_event\_id\_2018\_2020.tif`, `results/figures/fig6\_event\_sizes.png`, `results/figures/maps/map8\_impact\_patches.png`|

## Folder structure

```
harz\_np\_drought\_diversity/
├── gee/                     Google Earth Engine scripts (JavaScript, run in the Code Editor)
├── python/                  local analysis; config.py holds all paths (relative to this folder)
├── data/
│   ├── raw/gee\_exports/     files exported from GEE (see its README)
│   ├── raw/study\_area/      park zoning shapefiles as downloaded (dl-de/by-2-0, see its README)
│   ├── raw/context/         Natural Earth boundaries (downloaded by 04\_maps.py, not tracked)
│   └── processed/           tables and rasters written by the Python scripts
├── results/
│   ├── figures/             figures and maps (maps/)
│   └── tables/              model and event tables
├── docs/                    report (PDF)
├── environment.yml          conda environment
├── CITATION.cff, .zenodo.json, LICENSE
```

## How to reproduce

1. **GEE:** reproject the two park shapefiles in `data/raw/study\_area/Harz\_Gebietsgliederung/` to EPSG:25832 (they use a zone-prefixed UTM system), upload them as table assets and change the asset paths at the top of each script in `gee/`. Run the scripts in order and start the export tasks. Copy the exported files from Google Drive to `data/raw/gee\_exports/` (keep the file names). The exported files used for the results are already included, so this step is only needed to recreate them.
2. **Park shapefiles:** included unchanged in `data/raw/study\_area/Harz\_Gebietsgliederung/`; the Python scripts reproject them to EPSG:25832 themselves.
3. **Python:**

```
   conda env create -f environment.yml
   conda activate harz-drought
   python python/01\_build\_cell\_table.py
   python python/02\_analysis.py
   python python/03\_pre\_drought\_check.py
   python python/04\_maps.py
   python python/05\_event\_detection.py
   ```

   The first run of `04\_maps.py` downloads Natural Earth state boundaries (public domain) to `data/raw/context/` for the overview map; if the download fails, the script says where to save the file by hand.
All paths are set in `python/config.py` relative to the repository root, so the scripts run from any working directory.

## Data sources

* Landsat 5, 7, 8 and 9 Collection 2 Level-2 surface reflectance (USGS), via Google Earth Engine
* Sentinel-2 Level-2A surface reflectance, harmonised (`COPERNICUS/S2\_SR\_HARMONIZED`), via Google Earth Engine
* CORINE Land Cover 2012 (Copernicus Land Monitoring Service)
* Hansen et al. Global Forest Change v1.11 (University of Maryland)
* SRTM 1 arc-second DEM (NASA / USGS)
* Natural Earth 1:10m admin-1 states and provinces (public domain), for the overview map only
* Gebietsgliederung Nationalpark Harz (`Naturbereiche\_NI`, `Naturbereiche\_SAH`), Niedersächsisches Ministerium für Umwelt, Energie und Klimaschutz, via NUMIS (https://numis.niedersachsen.de/trefferanzeige?docuuid=A85B671C-1783-4C1F-8B62-BC892AA50EAA), Datenlizenz Deutschland – Namensnennung 2.0 (dl-de/by-2-0). Included unchanged; reprojected copies were used as GEE assets (see `data/raw/study\_area/README.md`).

## Methods notes and limitations

* **Proxies, not diversity:** spectral heterogeneity, texture and the leaf-type proxy are remote-sensing signals, not field-measured species or structural diversity. NDVI CV also picks up gaps and dying trees; texture overlaps with the leaf-type proxy.
* **What NDMI shows:** canopy water content and greenness. A low z can mean drought stress, bark beetle mortality or clearing of dead trees; "stable forest" excludes canopy loss before 2018 but not salvage logging after 2018.
* **Sensor offset:** before correction, baseline z-scores jumped by about +1 at 2013 (start of Landsat 8). An empirical offset of +0.088 NDMI was added to the TM/ETM+ values; afterwards the baseline years of both sensor eras centre around 0.
* Minimum of 2 clear observations per pixel and summer; the baseline needs at least 8 valid years; baseline SD floor of 0.02.
* Summer 2021 covers only about 55% of the stable forest (few clear scenes) and is not used in the models.
* z-scores become very large in 2020–2021 because the pre-drought variability of dense spruce was low; robust summaries (medians, shares, capped means) are used per cell, and event intensity (peak z) is not interpreted.
* Leaf-type proxy: deciduous larch counts as "broadleaf"; the broadleaf thresholds are own choices and are tested at 0.15, 0.20 and 0.25 (the main measure is the continuous cell-mean dNDVI). About 2.7% of stable-forest pixels had negative dNDVI (likely low-sun or residual cloud effects) and count as non-deciduous. CORINE 2012 classifies 99% of the stable forest as coniferous and is therefore not used as the leaf-type measure.
* Pre-drought anomalies (2013–2017) lie inside the 2000–2017 baseline, which slightly understates early damage.
* Residual spatial autocorrelation remains after block-clustered standard errors; with 144 cells in 18 blocks, p-values may be optimistic.
* Space-time events use annual summer composites: recovery and timing within a season cannot be measured.
* One protected area with a narrow broadleaf gradient; no field validation; thresholds (z ≤ −1.5, dNDVI > 0.15, 1 km cells) are own choices.
* `park\_frac` in the step 2 tables is always 1 (GEE `unmask()` keeps the clipped footprint); `forest\_frac` is the stable-forest share of the in-park part of each cell. The in-park area is therefore recomputed locally from the shapefiles (`inpark\_km2`), and cells below `MIN\_INPARK\_KM2` (0.25 km²) are excluded (11 of 171 cells have < 0.05 km² inside the park).

## Licence

Code: MIT (see `LICENSE`). Derived data, results and the report: CC BY 4.0. The park zoning shapefiles keep their original licence, dl-de/by-2-0.

## Citation

Raghu, D. (2026). *Forest diversity and the 2018–2021 drought in Harz National Park: code and data* (v1.0.0) \[Software and data]. Zenodo. https://doi.org/10.5281/zenodo.25661610

All versions (always the latest): https://doi.org/10.5281/zenodo.25661609. See `CITATION.cff` for the machine-readable citation.

## Author

Danush Raghu · ORCID [0009-0004-4891-7165](https://orcid.org/0009-0004-4891-7165)

