"""
Step 3b: build the per-cell table for the Harz NP drought analysis (runs locally, no GEE).

Inputs  (data/raw/gee_exports/ and data/raw/study_area/, see config.py):
  - HarzNP_NDMI_z_2018_2021_100m_v2.tif  (step 1c): z2018, z2019, z2020, z2021, minZ_2018_19 (x100), baseYears
  - HarzNP_diversity_2017_1km_v2.csv     (step 2)
  - HarzNP_broadleaf_2017_1km_v2.csv     (step 2b)
  - HarzNP_topography_1km.csv            (step 3a)
  - original park zoning shapefiles (Naturbereiche_NI, Naturbereiche_SAH; reprojected to EPSG:25832 here)
Output  (data/processed/): HarzNP_cells.csv  (one row per 1 km cell)

Run from the repository root:   python python/01_build_cell_table.py
"""
import numpy as np
import pandas as pd
import rasterio

from config import (TIF_Z as TIF, DIV_CSV, BL_CSV, TOPO_CSV, PARK_FILES,
                    ZERO_IS_NODATA, STRONG, GRID, CELL_TABLE as OUT)

BANDS = ["z2018", "z2019", "z2020", "z2021", "minZ_2018_19", "baseYears"]

# ---- 1. Read raster and turn every pixel into a row ----
with rasterio.open(TIF) as src:
    arr = src.read().astype("float64")
    tr = src.transform
    nod = src.nodata
    print("Raster:", src.count, "bands,", src.res, "m,", src.crs, "| nodata =", nod)
    if str(src.crs).split(":")[-1] != "25832":
        raise SystemExit("Raster is not in EPSG:25832 - stop and check the export.")

if arr.shape[0] != len(BANDS):
    raise SystemExit(f"Expected {len(BANDS)} bands, found {arr.shape[0]}.")

for i in range(arr.shape[0]):
    bad = ~np.isfinite(arr[i]) | (arr[i] == -32768)
    if nod is not None:
        bad |= arr[i] == nod
    if ZERO_IS_NODATA:
        bad |= arr[i] == 0
    arr[i][bad] = np.nan

rows, cols = np.indices(arr.shape[1:])
xs = tr.c + (cols + 0.5) * tr.a
ys = tr.f + (rows + 0.5) * tr.e

px = pd.DataFrame({b: arr[i].ravel() for i, b in enumerate(BANDS)})
for b in BANDS[:5]:
    px[b] = px[b] / 100.0                       # back to real z values
px["cx"] = np.floor(xs.ravel() / GRID).astype(int)
px["cy"] = np.floor(ys.ravel() / GRID).astype(int)
px = px[px["z2018"].notna() | px["z2019"].notna() | px["z2020"].notna()]
print("Valid forest pixels (100 m):", len(px))

# Onset: first year 2018-2020 with z <= STRONG (2021 left out: only ~55% coverage)
onset = pd.Series(np.nan, index=px.index)
for yr in [2020, 2019, 2018]:                   # reverse order so the earliest wins
    onset[px[f"z{yr}"] <= STRONG] = yr
onset[onset.isna() & px[["z2018", "z2019", "z2020"]].notna().all(axis=1)] = 2021  # not by 2020
px["onset"] = onset

# ---- 2. Aggregate pixels to 1 km cells ----
g = px.groupby(["cx", "cy"])
cell = pd.DataFrame({"n_px": g["z2020"].count()})
for yr in [2018, 2019, 2020, 2021]:
    z = f"z{yr}"
    cell[f"{z}_median"] = g[z].median()
    cell[f"{z}_mean_capped"] = g[z].apply(lambda s: s.clip(lower=-10).mean())
    cell[f"share_strong_{yr}"] = g[z].apply(lambda s: (s <= STRONG).sum() / s.notna().sum()
                                            if s.notna().sum() else np.nan)
cell["minZ_1819_median"] = g["minZ_2018_19"].median()
cell["onset_mean"] = g["onset"].mean()
cell["share_onset_2018"] = g["onset"].apply(lambda s: (s == 2018).mean())
cell["coverage_2021"] = g["z2021"].count() / g["z2020"].count()
cell["baseYears_median"] = g["baseYears"].median()
cell = cell.reset_index()

# ---- 3. Join the step 2, 2b and 3a tables (by cell position, not by ID) ----
def with_key(df):
    df = df.copy()
    df["cx"] = np.floor(df["x"] / GRID).astype(int)
    df["cy"] = np.floor(df["y"] / GRID).astype(int)
    return df

div = with_key(pd.read_csv(DIV_CSV))
div["ndvi_cv"] = div["NDVI_stdDev"] / div["NDVI_mean"]
div = div[["cell_id", "cx", "cy", "x", "y", "forest_frac", "NDVI_mean", "ndvi_cv",
           "B8_contrast_mean", "B8_var_mean"]]

bl = pd.read_csv(BL_CSV)[["cell_id", "dNDVI", "bl_015", "bl_020", "n_leafoff"]]
topo = pd.read_csv(TOPO_CSV)[["cell_id", "elev", "slope", "northness"]]

tab = div.merge(bl, on="cell_id", how="left").merge(topo, on="cell_id", how="left")
tab = tab.merge(cell, on=["cx", "cy"], how="left")

print("Cells in diversity table:", len(div),
      "| with impact data:", tab["n_px"].notna().sum(),
      "| with broadleaf:", tab["dNDVI"].notna().sum(),
      "| with topography:", tab["elev"].notna().sum())

# ---- 4. Park zone shares and in-park area (local, from the shapefiles) ----
if PARK_FILES and all(p.exists() for p in PARK_FILES):
    import geopandas as gpd
    from shapely.geometry import box
    park = pd.concat([gpd.read_file(f).to_crs(25832) for f in PARK_FILES], ignore_index=True)
    park = gpd.GeoDataFrame(park, geometry="geometry", crs=25832)
    zone_col = next((c for c in park.columns if c.lower().startswith("zone")), None)
    cells_gdf = gpd.GeoDataFrame(
        tab[["cell_id", "cx", "cy"]].copy(),
        geometry=[box(cx * GRID, cy * GRID, (cx + 1) * GRID, (cy + 1) * GRID)
                  for cx, cy in zip(tab["cx"], tab["cy"])], crs=25832)
    cols_keep = ["geometry"] + ([zone_col] if zone_col else [])
    inter = gpd.overlay(cells_gdf, park[cols_keep], how="intersection")
    inter["a"] = inter.area
    tab = tab.merge((inter.groupby("cell_id")["a"].sum() / 1e6).rename("inpark_km2"),
                    on="cell_id", how="left")
    if zone_col:
        dyn = inter[inter[zone_col].astype(str).str.contains("dynamik", case=False)]
        tab = tab.merge((dyn.groupby("cell_id")["a"].sum() / 1e6).rename("dyn_km2"),
                        on="cell_id", how="left")
        tab["share_naturdynamik"] = tab["dyn_km2"].fillna(0) / tab["inpark_km2"]
        tab = tab.drop(columns="dyn_km2")
        print("Zones found:", sorted(park[zone_col].astype(str).unique()))
    else:
        print("No 'Zone' field found - zone share skipped.")
else:
    print("Park shapefiles not found (see config.PARK_FILES) - zone share and in-park area skipped.")

tab.to_csv(OUT, index=False)
print("\nWritten:", OUT, "with", len(tab), "cells and", tab.shape[1], "columns")
show = ["n_px", "z2018_median", "z2019_median", "z2020_median", "share_strong_2019",
        "onset_mean", "coverage_2021", "dNDVI", "ndvi_cv", "elev"]
print(tab[[c for c in show if c in tab.columns]].describe().T.round(3).to_string())
