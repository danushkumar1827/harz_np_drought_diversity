"""
Step 6: maps for the report and presentations (runs locally, no GEE, no background tiles).

Inputs : park shapefiles (data/raw/study_area/), HarzNP_NDMI_z_2018_2021_100m_v2.tif,
         HarzNP_dNDVI_2017_20m.tif, data/processed/HarzNP_cells.csv, HarzNP_pre_drought_z_1km.csv,
         Natural Earth state boundaries (downloaded once to data/raw/context/, public domain)
Outputs: results/figures/maps/  (PNG, 300 dpi)
  map1_study_area.png            overview (federal states) + park with stable forest
  map2_ndmi_z_2018_2021.png      pixel z-scores 2018–2021 (pre- to post-drought sequence)
  map3_onset_year.png            first year with z <= -1.5 (pixel level)
  map4_leaf_type_dNDVI.png       Sentinel-2 leaf-type proxy 2017 (20 m)
  map5_pre_post_cells.png        cells: pre-drought z 2015–2017, z 2020, change
  map6_diversity_cells.png       cells: leaf type, NDVI CV, texture (2017)
  map7_strong_share_cells.png    cells: share of forest strongly below normal 2018/2019/2020

Run from the repository root:   python python/04_maps.py
"""
import urllib.request
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from shapely.geometry import box
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch, Rectangle, Polygon as MplPolygon, ConnectionPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MultipleLocator

from config import (TIF_Z, TIF_DNDVI, CELL_TABLE, PRE_CSV, PARK_FILES, MAPS, GRID,
                    ZERO_IS_NODATA, STRONG, MIN_INPARK_KM2, MIN_PX, NE_STATES_URL, NE_STATES_ZIP)

# ---------------- style settings (change here) ----------------
DPI = 300
FONT = 11
plt.rcParams.update({"font.size": FONT, "font.family": "serif",
                     "font.serif": ["Garamond", "Georgia", "Times New Roman", "DejaVu Serif"],
                     "hatch.linewidth": 0.3})
FOREST = "#4CAF50"              # stable forest (as in the reference map)
STUDY_RED = "#E32626"
NONFOREST = "#FFFFFF"           # park area that is not stable forest
GRIDLINE = "#D0D0D0"
Z_BOUNDS = [-30, -6, -3, -1.5, -0.5, 0.5, 1.5, 30]
Z_COLOURS = ["#543005", "#8C510A", "#D8B365", "#F6E8C3", "#F5F5F5", "#C7EAE5", "#5AB4AC"]
Z_LABELS = ["< −6", "−6 to −3", "−3 to −1.5", "−1.5 to −0.5", "−0.5 to 0.5", "0.5 to 1.5", "> 1.5"]
OVERVIEW_HALF = 150_000         # half-width of the overview window around the park (m)
# ---------------------------------------------------------------


# ---------- helpers ----------
def load_park():
    parts = []
    for f, state in zip(PARK_FILES, ["Lower Saxony", "Saxony-Anhalt"]):
        g = gpd.read_file(f).to_crs(25832)
        g["state"] = state
        parts.append(g[["Zone", "state", "geometry"]])
    park = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), crs=25832)
    states = park.dissolve(by="state").reset_index()
    geom = park.union_all() if hasattr(park, "union_all") else park.unary_union
    return states, gpd.GeoSeries([geom], crs=25832)


def load_admin1(window):
    """Natural Earth admin-1 (public domain); downloaded once and cached."""
    if not NE_STATES_ZIP.exists():
        print("  downloading Natural Earth state boundaries (once, ~14 MB) ...")
        try:
            urllib.request.urlretrieve(NE_STATES_URL, NE_STATES_ZIP)
        except Exception as e:
            print(f"  download failed ({type(e).__name__}). Download it manually from\n  {NE_STATES_URL}\n"
                  f"  and save it as {NE_STATES_ZIP}. The overview panel is skipped for now.")
            return None
    adm = gpd.read_file(NE_STATES_ZIP)
    adm = adm.to_crs(25832)
    adm = adm[adm.intersects(window)].copy()
    adm["geometry"] = adm.geometry.intersection(window)
    return adm


def read_raster(path, band, scale=100.0, zero_nodata=False):
    with rasterio.open(path) as src:
        a = src.read(band).astype("float64")
        nod = src.nodata
        b = src.bounds
    bad = ~np.isfinite(a) | (a == -32768)
    if nod is not None:
        bad |= a == nod
    if zero_nodata:
        bad |= a == 0
    a[bad] = np.nan
    return a / scale, (b.left, b.right, b.bottom, b.top)


def coord_frame(ax, step, labels=("bottom", "left"), fontsize=FONT - 2):
    """Coordinate labels like '600000E' / '5740000N' with light grid lines."""
    ax.xaxis.set_major_locator(MultipleLocator(step))
    ax.yaxis.set_major_locator(MultipleLocator(step))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}E"))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}N"))
    ax.grid(True, color=GRIDLINE, lw=0.4, zorder=0)
    ax.tick_params(labelsize=fontsize, length=2,
                   top="top" in labels, labeltop="top" in labels,
                   bottom="bottom" in labels, labelbottom="bottom" in labels,
                   left="left" in labels, labelleft="left" in labels,
                   right="right" in labels, labelright="right" in labels)
    for lab in ax.get_yticklabels():
        lab.set_rotation(90); lab.set_va("center")
    ax.set_xlabel(""); ax.set_ylabel("")
    for s in ax.spines.values():
        s.set_linewidth(0.8)


from pyproj import Transformer
_TO_LL = Transformer.from_crs(25832, 4326, always_xy=True)
_TO_UTM = Transformer.from_crs(4326, 25832, always_xy=True)


def _dms(v, pos, neg):
    t = int(round(abs(v) * 3600))
    d, m, sec = t // 3600, (t % 3600) // 60, t % 60
    return f"{d}°{m:02d}′{sec:02d}″{pos if v >= 0 else neg}"


def dms_frame(ax, lon_step, lat_step, sides=("bottom", "left", "top", "right"), fontsize=FONT):
    """Geographic grid (degrees, minutes, seconds) drawn on a UTM map; labels where grid lines meet the frame."""
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(""); ax.set_ylabel("")
    for sp in ax.spines.values():
        sp.set_linewidth(0.8)
    corners = np.array(_TO_LL.transform([x0, x1, x0, x1], [y0, y0, y1, y1]))
    lo0, lo1 = corners[0].min(), corners[0].max(); la0, la1 = corners[1].min(), corners[1].max()
    lons = np.arange(np.ceil(lo0 / lon_step) * lon_step, lo1 + 1e-9, lon_step)
    lats = np.arange(np.ceil(la0 / lat_step) * lat_step, la1 + 1e-9, lat_step)
    # grid lines (slightly curved in UTM)
    for L in lons:
        yy = np.linspace(la0 - 0.5, la1 + 0.5, 200)
        gx, gy = _TO_UTM.transform(np.full_like(yy, L), yy)
        ax.plot(gx, gy, color=GRIDLINE, lw=0.5, zorder=0.5)
    for B in lats:
        xx = np.linspace(lo0 - 0.5, lo1 + 0.5, 200)
        gx, gy = _TO_UTM.transform(xx, np.full_like(xx, B))
        ax.plot(gx, gy, color=GRIDLINE, lw=0.5, zorder=0.5)
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
    n = 500
    edge = {"bottom": (np.linspace(x0, x1, n), np.full(n, y0)), "top": (np.linspace(x0, x1, n), np.full(n, y1)),
            "left": (np.full(n, x0), np.linspace(y0, y1, n)), "right": (np.full(n, x1), np.linspace(y0, y1, n))}
    for side in sides:
        ex, ey = edge[side]
        lon, lat = _TO_LL.transform(ex, ey)
        horiz = side in ("bottom", "top")
        vals, along = (lons, lon) if horiz else (lats, lat)
        pos_m = ex if horiz else ey
        for v in vals:
            if not (along.min() <= v <= along.max()):
                continue
            order = np.argsort(along)
            pm = np.interp(v, along[order], pos_m[order])
            lo, hi = (x0, x1) if horiz else (y0, y1)
            if not (0.07 <= (pm - lo) / (hi - lo) <= 0.93):      # skip labels near corners
                continue
            lab = _dms(v, "E", "W") if horiz else _dms(v, "N", "S")
            if side == "bottom":
                ax.annotate(lab, (pm, 0), xycoords=ax.get_xaxis_transform(), xytext=(0, -4), textcoords="offset points",
                            ha="center", va="top", fontsize=fontsize)
                ax.plot([pm, pm], [0, 0.012], transform=ax.get_xaxis_transform(), color="black", lw=0.8, clip_on=False)
            elif side == "top":
                ax.annotate(lab, (pm, 1), xycoords=ax.get_xaxis_transform(), xytext=(0, 4), textcoords="offset points",
                            ha="center", va="bottom", fontsize=fontsize)
                ax.plot([pm, pm], [0.988, 1], transform=ax.get_xaxis_transform(), color="black", lw=0.8, clip_on=False)
            elif side == "left":
                ax.annotate(lab, (0, pm), xycoords=ax.get_yaxis_transform(), xytext=(-4, 0), textcoords="offset points",
                            ha="center", va="bottom", rotation=90, fontsize=fontsize, rotation_mode="anchor")
                ax.plot([0, 0.012], [pm, pm], transform=ax.get_yaxis_transform(), color="black", lw=0.8, clip_on=False)
            else:
                ax.annotate(lab, (1, pm), xycoords=ax.get_yaxis_transform(), xytext=(4, 0), textcoords="offset points",
                            ha="center", va="bottom", rotation=270, fontsize=fontsize, rotation_mode="anchor")
                ax.plot([0.988, 1], [pm, pm], transform=ax.get_yaxis_transform(), color="black", lw=0.8, clip_on=False)


LON_STEP, LAT_STEP = 10 / 60, 5 / 60          # park maps: 10' longitude, 5' latitude (about 3 labels per side)


def set_extent(ax, geom_bounds, pad):
    x0, y0, x1, y1 = geom_bounds
    ax.set_xlim(x0 - pad, x1 + pad); ax.set_ylim(y0 - pad, y1 + pad)
    ax.set_aspect("equal")


def north_arrow(ax, xy=(0.07, 0.86), size=0.07):  # noqa
    """Two-tone triangular north arrow (as in the reference map)."""
    x, y = xy
    w = size * 0.45
    left = MplPolygon([[x, y + size], [x - w, y], [x, y + size * 0.28]], closed=True,
                      transform=ax.transAxes, fc="white", ec="black", lw=0.7, zorder=20)
    right = MplPolygon([[x, y + size], [x + w, y], [x, y + size * 0.28]], closed=True,
                       transform=ax.transAxes, fc="#8A8A8A", ec="black", lw=0.7, zorder=20)
    ax.add_patch(left); ax.add_patch(right)


def scale_bar(ax, length_m, loc=(0.05, 0.05), fontsize=FONT - 1, mid=None):
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    bx = x0 + loc[0] * (x1 - x0); by = y0 + loc[1] * (y1 - y0)
    h = 0.018 * (y1 - y0)
    ax.add_patch(Rectangle((bx, by), length_m / 2, h, fc="black", ec="black", lw=0.6, zorder=20))
    ax.add_patch(Rectangle((bx + length_m / 2, by), length_m / 2, h, fc="white", ec="black", lw=0.6, zorder=20))
    mid = length_m >= 10000 if mid is None else mid          # no middle label on short bars
    ticks = [(bx, "0")] + ([(bx + length_m / 2, f"{length_m / 2000:g}")] if mid else []) + \
            [(bx + length_m, f"{length_m / 1000:g} km")]
    for xx, t in ticks:
        ax.text(xx, by + 1.6 * h, t, ha="center", va="bottom", fontsize=fontsize, zorder=20)


def title_box(fig, text, rect=(0.01, 0.92, 0.98, 0.07), fontsize=FONT + 8):
    tax = fig.add_axes(rect)
    tax.set_xticks([]); tax.set_yticks([])
    tax.text(0.5, 0.5, text, ha="center", va="center", fontsize=fontsize, fontweight="bold")
    for s in tax.spines.values():
        s.set_linewidth(0.8)
    return tax


def legend_box(ax, handles, title="LEGEND", loc="lower left", ncol=1, fontsize=FONT + 1):
    leg = ax.legend(handles=handles, loc=loc, ncol=ncol, fontsize=fontsize, title=title,
                    title_fontproperties={"weight": "bold", "size": fontsize + 1},
                    frameon=True, fancybox=False, edgecolor="black", framealpha=1)
    leg.get_frame().set_linewidth(0.8)
    leg._legend_box.align = "left"
    return leg


def outer_frame(fig):
    fig.add_artist(Rectangle((0.005, 0.005), 0.99, 0.99, transform=fig.transFigure,
                             fill=False, ec="black", lw=0.8))


def park_layers(ax, outline, states, fill=True):
    if fill:
        outline.plot(ax=ax, color=NONFOREST, edgecolor="none", zorder=1)
    states.boundary.plot(ax=ax, color="#333333", lw=0.4, ls=":", zorder=6)
    outline.boundary.plot(ax=ax, color="black", lw=0.9, zorder=7)


def cells_gdf(df):
    return gpd.GeoDataFrame(df.copy(), crs=25832, geometry=[
        box(np.floor(x / GRID) * GRID, np.floor(y / GRID) * GRID,
            np.floor(x / GRID) * GRID + GRID, np.floor(y / GRID) * GRID + GRID)
        for x, y in zip(df["x"], df["y"])])


def save(fig, name):
    fig.savefig(MAPS / name, dpi=DPI, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  written:", name)


z_cmap = ListedColormap(Z_COLOURS)
z_norm = BoundaryNorm(Z_BOUNDS, z_cmap.N)
z_handles = [Patch(fc=c, ec="#999999", lw=0.3, label=l) for c, l in zip(Z_COLOURS, Z_LABELS)]
base_handles = [Line2D([], [], color="black", lw=0.9, label="National park boundary"),
                Line2D([], [], color="#333333", lw=0.6, ls=":", label="State border (NI / ST)")]

# ---------- data ----------
print("Loading data ...")
states, outline = load_park()
pb = outline.total_bounds
z = {yr: read_raster(TIF_Z, i + 1, zero_nodata=ZERO_IS_NODATA) for i, yr in enumerate([2018, 2019, 2020, 2021])}
extent_z = z[2018][1]
forest = np.isfinite(z[2018][0]) | np.isfinite(z[2019][0]) | np.isfinite(z[2020][0])

cells = pd.read_csv(CELL_TABLE)
cells = cells[(cells["inpark_km2"] >= MIN_INPARK_KM2) & (cells["n_px"] >= MIN_PX)].copy()
cells["log_tex"] = np.log(cells["B8_contrast_mean"])
pre = pd.read_csv(PRE_CSV)
pre["pre_z_1517"] = pre[["z2015", "z2016", "z2017"]].mean(axis=1)
cells = cells.merge(pre[["cell_id", "pre_z_1517"]], on="cell_id", how="left")
cells["change_z"] = cells["z2020_median"] - cells["pre_z_1517"]
cg = cells_gdf(cells)
print(f"  {len(cells)} cells used (same filter as the analysis)")


def single_map(title, draw, handles, legend_title="LEGEND", figsize=(10, 9.2)):
    """One map in the reference style: title box, coordinate frame, north arrow, scale bar, legend."""
    fig = plt.figure(figsize=figsize)
    title_box(fig, title, rect=(0.01, 0.92, 0.98, 0.07))
    ax = fig.add_axes([0.09, 0.04, 0.82, 0.83])
    draw(ax)
    set_extent(ax, pb, 1500)
    dms_frame(ax, LON_STEP, LAT_STEP, fontsize=FONT)
    north_arrow(ax, xy=(0.92, 0.85))
    scale_bar(ax, 10000, loc=(0.62, 0.04), fontsize=FONT)
    legend_box(ax, handles, title=legend_title, loc="upper left")
    outer_frame(fig)
    return fig


# ---------- Map 1: study area ----------
print("Map 1: study area")
cx_, cy_ = outline.iloc[0].centroid.x, outline.iloc[0].centroid.y
window = box(cx_ - OVERVIEW_HALF, cy_ - OVERVIEW_HALF, cx_ + OVERVIEW_HALF, cy_ + OVERVIEW_HALF)
adm = load_admin1(window)

fig = plt.figure(figsize=(14, 9))
title_box(fig, "Harz National Park, Germany", rect=(0.01, 0.915, 0.98, 0.075))

# left: overview
ov = fig.add_axes([0.06, 0.37, 0.41, 0.50])
if adm is not None and len(adm):
    adm.plot(ax=ov, color="white", edgecolor="black", lw=0.6, zorder=2)
    for _, r in adm.iterrows():
        p = r.geometry.representative_point()
        if window.buffer(-15000).contains(p):
            ov.text(p.x, p.y, r.get("name_en") or r.get("name", ""), ha="center", va="center",
                    fontsize=FONT + 1, color="#333333", zorder=3)
outline.plot(ax=ov, color=STUDY_RED, edgecolor="#8B0000", lw=0.4, zorder=4)
ov.set_xlim(window.bounds[0], window.bounds[2]); ov.set_ylim(window.bounds[1], window.bounds[3])
ov.set_aspect("equal")
dms_frame(ov, 1.0, 1.0, fontsize=FONT)
north_arrow(ov, xy=(0.08, 0.80), size=0.10)
scale_bar(ov, 100000, loc=(0.08, 0.06), fontsize=FONT)

# legend panel (bottom left)
lg = fig.add_axes([0.04, 0.03, 0.44, 0.29]); lg.axis("off")
legend_box(lg, [Patch(fc=FOREST, label="Stable forest analysed\n(CORINE 2012 forest, no canopy loss before 2018)"),
                Patch(fc=STUDY_RED, label="Study area (Harz National Park)"),
                Patch(fc="white", ec="black", lw=0.6, label="Federal states"),
                Line2D([], [], color="#333333", lw=0.6, ls=":", label="State border within the park")],
           loc="upper left")
lg.text(0.0, 0.0, "Park boundary: Gebietsgliederung Nationalpark Harz, Nds. MU (NUMIS), dl-de/by-2-0\n"
        "State boundaries: Natural Earth (public domain)\nCRS: ETRS89 / UTM zone 32N (EPSG:25832)",
        transform=lg.transAxes, fontsize=FONT, color="#333333", va="bottom")

# right: park with stable forest
mn = fig.add_axes([0.51, 0.03, 0.47, 0.86])
outline.plot(ax=mn, color="white", edgecolor="none", zorder=1)
fm = np.where(forest, 1.0, np.nan)
mn.imshow(fm, extent=extent_z, origin="upper", cmap=ListedColormap([FOREST]), interpolation="nearest", zorder=3)
park_layers(mn, outline, states, fill=False)
set_extent(mn, pb, 1200)
dms_frame(mn, LON_STEP, LAT_STEP, fontsize=FONT)
north_arrow(mn)
scale_bar(mn, 10000, loc=(0.62, 0.04), fontsize=FONT)

# connector lines from the study area in the overview to the main panel
x0, y0, x1, y1 = pb
for (xa, ya), (xb, yb) in [((x1, y1), (0, 1)), ((x1, y0), (0, 0))]:
    fig.add_artist(ConnectionPatch(xyA=(xa, ya), coordsA=ov.transData, xyB=(xb, yb), coordsB=mn.transAxes,
                                   color="black", lw=0.6, zorder=30))
outer_frame(fig)
save(fig, "map1_study_area.png")

# ---------- Map 2: z-score sequence 2018–2021 ----------
print("Map 2: NDMI z-scores 2018–2021")
fig = plt.figure(figsize=(14, 15))
title_box(fig, "Drought impact on stable forest: summer NDMI z-scores 2018–2021", rect=(0.01, 0.94, 0.98, 0.05),
          fontsize=FONT + 13)
pos = [[0.07, 0.545, 0.41, 0.335], [0.56, 0.545, 0.41, 0.335], [0.07, 0.135, 0.41, 0.335], [0.56, 0.135, 0.41, 0.335]]
for p, yr in zip(pos, [2018, 2019, 2020, 2021]):
    ax = fig.add_axes(p)
    outline.plot(ax=ax, color=NONFOREST, edgecolor="none", zorder=1)
    ax.imshow(z[yr][0], extent=extent_z, origin="upper", cmap=z_cmap, norm=z_norm, interpolation="nearest", zorder=3)
    park_layers(ax, outline, states, fill=False)
    set_extent(ax, pb, 1200)
    dms_frame(ax, LON_STEP, LAT_STEP, sides=("bottom", "left"), fontsize=FONT + 3)
    valid = np.isfinite(z[yr][0])
    share = (z[yr][0][valid] <= STRONG).mean() if valid.any() else np.nan   # share of valid forest pixels only
    cov = " (partial coverage)" if yr == 2021 else ""
    ax.set_title(f"Summer {yr}{cov}\n{share * 100:.0f}% of valid forest pixels with z ≤ {STRONG}",
                 fontsize=FONT + 7)
    north_arrow(ax, size=0.08)
    scale_bar(ax, 5000, loc=(0.72, 0.05), fontsize=FONT + 3)
lax = fig.add_axes([0.04, 0.005, 0.92, 0.10]); lax.axis("off")
legend_box(lax, z_handles + [Patch(fc=NONFOREST, ec="#999999", lw=0.3, label="Not stable forest / no data")],
           title="Summer NDMI z-score vs 2000–2017 (negative = drier canopy)", loc="center", ncol=4,
           fontsize=FONT + 5)
outer_frame(fig)
save(fig, "map2_ndmi_z_2018_2021.png")

# ---------- Map 3: onset year ----------
print("Map 3: onset year")
onset = np.full(z[2018][0].shape, np.nan)
for code, yr in [(4, 2020), (3, 2019), (2, 2018)]:          # reverse so the earliest wins
    onset[z[yr][0] <= STRONG] = code
all_valid = np.isfinite(z[2018][0]) & np.isfinite(z[2019][0]) & np.isfinite(z[2020][0])
onset[np.isnan(onset) & all_valid] = 5
on_cols = ["#B71C1C", "#EF6C00", "#FDD835", "#9CCC65"]
on_labs = ["2018", "2019", "2020", "No strong decline 2018–2020"]
shares = [np.nansum(onset == k) / max(np.isfinite(onset).sum(), 1) * 100 for k in [2, 3, 4, 5]]


def draw3(ax):
    outline.plot(ax=ax, color=NONFOREST, edgecolor="none", zorder=1)
    ax.imshow(onset, extent=extent_z, origin="upper", cmap=ListedColormap(on_cols),
              norm=BoundaryNorm([1.5, 2.5, 3.5, 4.5, 5.5], 4), interpolation="nearest", zorder=3)
    park_layers(ax, outline, states, fill=False)


fig = single_map("Onset of strong NDMI decline (first summer with z ≤ −1.5)", draw3,
                 [Patch(fc=c, label=f"{l} ({s:.0f}%)") for c, l, s in zip(on_cols, on_labs, shares)]
                 + [Patch(fc=NONFOREST, ec="#999999", lw=0.3, label="Not stable forest, or a year missing")]
                 + base_handles, legend_title="First summer with z ≤ −1.5\n(% of forest pixels with data\nin 2018, 2019 and 2020)")
save(fig, "map3_onset_year.png")

# ---------- Map 4: leaf-type proxy ----------
print("Map 4: leaf-type proxy dNDVI")
dn, extent_d = read_raster(TIF_DNDVI, 1)
dn_bounds = [-1, 0.05, 0.10, 0.15, 0.20, 0.25, 1]
dn_cols = ["#FFFFE5", "#D9F0A3", "#ADDD8E", "#78C679", "#31A354", "#006837"]
dn_labs = ["< 0.05", "0.05–0.10", "0.10–0.15", "0.15–0.20", "0.20–0.25", "> 0.25"]


def draw4(ax):
    outline.plot(ax=ax, color=NONFOREST, edgecolor="none", zorder=1)
    ax.imshow(dn, extent=extent_d, origin="upper", cmap=ListedColormap(dn_cols),
              norm=BoundaryNorm(dn_bounds, 6), interpolation="nearest", zorder=3)
    park_layers(ax, outline, states, fill=False)


fig = single_map("Leaf-type proxy before the drought (Sentinel-2, 2017, 20 m)", draw4,
                 [Patch(fc=c, ec="#999999", lw=0.3, label=l) for c, l in zip(dn_cols, dn_labs)] + base_handles,
                 legend_title="dNDVI (summer − leaf-off)\nhigher = more deciduous")
save(fig, "map4_leaf_type_dNDVI.png")


# ---------- cell maps (three panels, same style) ----------
def cell_row(title, panels, name):
    fig = plt.figure(figsize=(17, 6.8))
    title_box(fig, title, rect=(0.01, 0.89, 0.98, 0.095))
    for i, (col, cmap, norm, sub, cbl, ticks) in enumerate(panels):
        ax = fig.add_axes([0.04 + i * 0.325, 0.09, 0.245, 0.74])
        outline.plot(ax=ax, color="#F2F2F2", edgecolor="none", zorder=1)
        cg.plot(ax=ax, column=col, cmap=cmap, norm=norm, edgecolor="white", linewidth=0.3, zorder=3)
        park_layers(ax, outline, states, fill=False)
        set_extent(ax, pb, 1200)
        dms_frame(ax, LON_STEP, LAT_STEP, sides=("bottom", "left") if i == 0 else ("bottom",), fontsize=FONT)
        ax.set_title(sub, fontsize=FONT + 3)
        north_arrow(ax, size=0.08)
        scale_bar(ax, 5000, loc=(0.72, 0.05), fontsize=FONT)
        cax = fig.add_axes([0.04 + i * 0.325 + 0.25, 0.18, 0.009, 0.58])
        cb = plt.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax, ticks=ticks,
                          spacing="uniform" if ticks is not None else "proportional")
        cb.set_label(cbl, fontsize=FONT + 1)
        cb.ax.tick_params(labelsize=FONT)
    fig.text(0.03, 0.02, f"1 km cells with ≥ {MIN_INPARK_KM2} km² inside the park and ≥ {MIN_PX} valid 100 m pixels "
             f"({len(cells)} cells); grey = park area not analysed.", fontsize=FONT + 1, color="#333333")
    outer_frame(fig)
    save(fig, name)


def qnorm(col, lo=0.02, hi=0.98):
    return plt.Normalize(cells[col].quantile(lo), cells[col].quantile(hi))


print("Map 5: pre- vs post-drought (cells)")
cell_row("Pre- to post-drought condition per 1 km cell", [
    ("pre_z_1517", plt.get_cmap("BrBG"), plt.Normalize(-2, 2), "Before: mean median z 2015–2017", "z-score", None),
    ("z2020_median", z_cmap, z_norm, "After: median z 2020", "z-score", Z_BOUNDS[1:-1]),
    ("change_z", plt.get_cmap("Reds_r"), plt.Normalize(-20, 0), "Change: z 2020 minus z 2015–2017", "Δ z", None),
], "map5_pre_post_cells.png")

print("Map 6: diversity before the drought (cells)")
cell_row("Forest diversity proxies before the drought (Sentinel-2, summer 2017)", [
    ("dNDVI", plt.get_cmap("YlGn"), qnorm("dNDVI"), "Leaf type (dNDVI)", "higher = more deciduous", None),
    ("ndvi_cv", plt.get_cmap("magma_r"), qnorm("ndvi_cv"), "Spectral heterogeneity (NDVI CV)", "coefficient of variation", None),
    ("log_tex", plt.get_cmap("cividis"), qnorm("log_tex"), "NIR texture (log GLCM contrast)", "log contrast", None),
], "map6_diversity_cells.png")

print("Map 7: share strongly below normal (cells)")
cell_row("Share of stable forest strongly below normal per 1 km cell", [
    (f"share_strong_{yr}", plt.get_cmap("OrRd"), plt.Normalize(0, 1), f"Summer {yr}",
     f"share with z ≤ {STRONG}", None) for yr in [2018, 2019, 2020]
], "map7_strong_share_cells.png")

print(f"\nAll maps written to {MAPS}")
