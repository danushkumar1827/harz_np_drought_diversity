"""
Central settings and paths for the analysis.

All paths are relative to the repository root, so the scripts run on any computer
as long as the folder structure is kept. Run the scripts from anywhere, e.g.
    python python/01_build_cell_table.py
"""
from pathlib import Path

# Repository root = the folder that contains 'python/', 'data/', 'results/'
ROOT = Path(__file__).resolve().parents[1]

# Folders
RAW = ROOT / "data" / "raw" / "gee_exports"     # files exported from Google Earth Engine
STUDY_AREA = ROOT / "data" / "raw" / "study_area" / "Harz_Gebietsgliederung"  # original park zoning files
CONTEXT = ROOT / "data" / "raw" / "context"        # Natural Earth state boundaries (downloaded by 04_maps.py)
PROCESSED = ROOT / "data" / "processed"         # tables created by the Python scripts
FIGURES = ROOT / "results" / "figures"
MAPS = FIGURES / "maps"
TABLES = ROOT / "results" / "tables"

# Input files (names as exported from GEE)
TIF_Z = RAW / "HarzNP_NDMI_z_2018_2021_100m_v2.tif"
TIF_DNDVI = RAW / "HarzNP_dNDVI_2017_20m.tif"
DIV_CSV = RAW / "HarzNP_diversity_2017_1km_v2.csv"
BL_CSV = RAW / "HarzNP_broadleaf_2017_1km_v2.csv"
TOPO_CSV = RAW / "HarzNP_topography_1km.csv"
HIST_CSV = RAW / "HarzNP_dNDVI_histogram_2017.csv"
PRE_CSV = RAW / "HarzNP_pre_drought_z_1km.csv"
PARK_FILES = [STUDY_AREA / "Naturbereiche_NI.shp", STUDY_AREA / "Naturbereiche_SAH.shp"]  # reprojected to EPSG:25832 in the script; [] to skip zones

NE_STATES_URL = "https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_1_states_provinces.zip"
NE_STATES_ZIP = CONTEXT / "ne_10m_admin_1_states_provinces.zip"

# Output files
CELL_TABLE = PROCESSED / "HarzNP_cells.csv"

# Analysis settings
ZERO_IS_NODATA = True   # the v2 GeoTIFF writes masked pixels as 0
STRONG = -1.5           # z threshold for "strongly below normal"
GRID = 1000             # cell size in metres (must match the GEE scripts)
MIN_INPARK_KM2 = 0.25   # step 4: drop sliver cells with less park area than this (and weight by area)
MIN_PX = 25             # step 4: minimum valid 100 m pixels per cell (= 0.25 km² of stable forest)

for _d in (PROCESSED, FIGURES, MAPS, TABLES, CONTEXT):
    _d.mkdir(parents=True, exist_ok=True)
