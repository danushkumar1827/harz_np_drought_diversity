"""
Step 6 - Space-time impact events (2018-2020)

Instead of judging each pixel and year on its own, this script groups strongly
below-normal pixels (z <= -1.5) that touch in space AND in time into "impact events"
(connected-component labelling of a space-time cube: year x row x column).

    2018  ##..      Pixels that are strong in one summer and touch (8 neighbours)
    2019  ###.  ->  form one patch; patches in consecutive summers that overlap or
    2020  .##.      touch are joined into the same event.

For every event it reports when it started and ended, how many summers it lasted,
its footprint, its area each year, its peak (lowest) z and a total impact
(sum of -z over all its pixel-years, in z x ha).

Input : data/raw/gee_exports/HarzNP_NDMI_z_2018_2021_100m_v2.tif (bands 1-3 = 2018-2020)
          and the park shapefiles (outline for the map)
Output: results/tables/events_2018_2020.csv         one row per event
        results/tables/events_overview.csv           totals and the largest events' shares
        results/tables/events_sensitivity.csv        threshold / connectivity variants
        results/tables/events_patches_per_summer.csv patches within each summer (2-D)
        data/processed/HarzNP_event_id_2018_2020.tif event id per pixel and year (0 = none)
        results/figures/fig6_event_sizes.png         size distribution and start/duration
        results/figures/maps/map8_impact_patches.png strong-decline patches per summer

Notes
- Uses only local files: no Google Earth Engine run is needed.
- 2021 is left out by default because only about half the forest has data that summer
  (set YEARS_USED below to (1, 2, 3, 4) to include it; missing pixels then count as "no event").
- When most of the forest is below the threshold (as in 2020), patches merge into one
  large event. The per-summer patch table and the stricter thresholds (-2, -3) in the
  sensitivity table show how fragmented or connected the impact was.
- Annual summer composites: "duration" is in summers; within-season timing and recovery
  cannot be measured with these data.

Run from the repository root (environment harz-drought):
    python python/05_event_detection.py
"""
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from scipy import ndimage
from pyproj import Transformer
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap  # noqa: E402

from config import (TIF_Z, PARK_FILES, PROCESSED, TABLES, FIGURES, MAPS,
                    ZERO_IS_NODATA, STRONG)

# ---------------- settings ----------------
YEARS_USED = (1, 2, 3)          # raster bands = summers 2018, 2019, 2020
YEAR0 = 2018
MIN_FOOTPRINT_HA = 5            # drop events smaller than 5 pixels (5 ha) as noise
CONNECTIVITY = "full"           # "full" = 26 neighbours in space-time; "pixel" = same pixel only across years
FONT = 12
plt.rcParams.update({"font.family": "serif", "font.size": FONT})

OUT_TIF = PROCESSED / "HarzNP_event_id_2018_2020.tif"


# ---------------- 1. read the z cube ----------------
def read_cube(path, bands):
    with rasterio.open(path) as src:
        if str(src.crs).split(":")[-1] != "25832":
            raise SystemExit("Raster is not in EPSG:25832 - stop and check the export.")
        a = src.read(list(bands)).astype("float64")
        nod, profile, tr = src.nodata, src.profile, src.transform
    bad = ~np.isfinite(a) | (a == -32768)
    if nod is not None:
        bad |= a == nod
    if ZERO_IS_NODATA:
        bad |= a == 0
    a[bad] = np.nan
    return a / 100.0, profile, tr


z, profile, tr = read_cube(TIF_Z, YEARS_USED)
years = [YEAR0 + b - 1 for b in YEARS_USED]
px_ha = abs(tr.a * tr.e) / 1e4
print(f"Cube: {z.shape[0]} summers x {z.shape[1]} x {z.shape[2]} pixels "
      f"({tr.a:.0f} m, {px_ha:.2f} ha per pixel)")
for i, y in enumerate(years):
    v = np.isfinite(z[i])
    print(f"  {y}: {v.sum():,} valid pixels, {np.mean(z[i][v] <= STRONG):.0%} with z <= {STRONG}")


# ---------------- 2. label space-time events ----------------
def structure(kind):
    if kind == "full":                        # touching in space or diagonally across years
        return np.ones((3, 3, 3), dtype=bool)
    s = np.zeros((3, 3, 3), dtype=bool)       # 8 neighbours within a year,
    s[1] = True                               # same pixel only between years
    s[0, 1, 1] = s[2, 1, 1] = True
    return s


def label_events(z, thr, kind, min_ha):
    strong = np.nan_to_num(z, nan=0.0) <= thr        # missing pixels are "no event"
    lab, n = ndimage.label(strong, structure=structure(kind))
    if n == 0:
        return lab, 0
    # footprint = number of distinct pixels an event covers in any summer
    flat = lab.reshape(lab.shape[0], -1)
    pix = np.tile(np.arange(flat.shape[1]), lab.shape[0])
    e = flat.ravel()
    keep = e > 0
    pairs = np.unique(np.stack([e[keep], pix[keep]]), axis=1)
    foot = np.bincount(pairs[0], minlength=n + 1)
    small = np.where(foot * px_ha < min_ha)[0]
    lab[np.isin(lab, small)] = 0
    # renumber 1..k, largest footprint first
    remaining = np.setdiff1d(np.unique(lab), [0])
    order = remaining[np.argsort(-foot[remaining], kind="stable")]
    lut = np.zeros(n + 1, dtype=np.int32)
    lut[order] = np.arange(1, len(order) + 1)
    return lut[lab], len(order)


lab, n_ev = label_events(z, STRONG, CONNECTIVITY, MIN_FOOTPRINT_HA)
print(f"\nEvents (z <= {STRONG}, connectivity '{CONNECTIVITY}', >= {MIN_FOOTPRINT_HA} ha): {n_ev}")
if n_ev == 0:
    raise SystemExit("No events found - check the raster and the threshold.")


# ---------------- 3. event table ----------------
to_ll = Transformer.from_crs(25832, 4326, always_xy=True)
T, H, W = lab.shape
rr, cc = np.indices((H, W))
rows = []
objs = ndimage.find_objects(lab)
for k, sl in enumerate(objs, start=1):
    sub = lab[sl] == k
    zs = z[sl]
    vals = zs[sub]
    t_idx = np.where(sub.any(axis=(1, 2)))[0] + sl[0].start
    fp = sub.any(axis=0)
    r = rr[sl[1], sl[2]][fp]
    c = cc[sl[1], sl[2]][fp]
    x = tr.c + (c.mean() + 0.5) * tr.a
    y = tr.f + (r.mean() + 0.5) * tr.e
    lon, lat = to_ll.transform(x, y)
    row = {"event_id": k,
           "start": int(years[t_idx.min()]), "end": int(years[t_idx.max()]),
           "summers_active": len(t_idx),
           "footprint_ha": fp.sum() * px_ha,
           "pixel_years": sub.sum(),
           "peak_z": np.nanmin(vals), "mean_z": np.nanmean(vals),
           "impact_z_ha": float(-np.nansum(vals) * px_ha),
           "centroid_lon": round(lon, 5), "centroid_lat": round(lat, 5)}
    for t in range(T):
        row[f"area_ha_{years[t]}"] = (sub[t - sl[0].start].sum() * px_ha
                                      if sl[0].start <= t < sl[0].stop else 0.0)
    rows.append(row)
ev = pd.DataFrame(rows)
ev.round(3).to_csv(TABLES / "events_2018_2020.csv", index=False)

tot_impact = ev["impact_z_ha"].sum()
tot_fp = ev["footprint_ha"].sum()
overview = {
    "n_events": n_ev,
    "total_footprint_ha": tot_fp,
    "largest_event_footprint_ha": ev["footprint_ha"].iloc[0],
    "largest_event_share_of_footprint": ev["footprint_ha"].iloc[0] / tot_fp,
    "top5_share_of_impact": ev.nlargest(5, "impact_z_ha")["impact_z_ha"].sum() / tot_impact,
    "share_events_one_summer": np.mean(ev["summers_active"] == 1),
    "share_footprint_in_multi_summer_events": ev.loc[ev["summers_active"] > 1, "footprint_ha"].sum() / tot_fp,
    "median_footprint_ha": ev["footprint_ha"].median(),
}
for s in years:
    overview[f"events_starting_{s}"] = int((ev["start"] == s).sum())
pd.Series(overview).to_frame("value").to_csv(TABLES / "events_overview.csv")

print("\nOverview:")
for k, v in overview.items():
    print(f"  {k:40s} {v:,.3f}" if isinstance(v, float) else f"  {k:40s} {v}")
print("\nLargest events:")
print(ev.head(10)[["event_id", "start", "end", "summers_active", "footprint_ha",
                   "peak_z", "mean_z", "impact_z_ha"]].round(2).to_string(index=False))


# ---------------- 4. sensitivity (no maps, numbers only) ----------------
sens = []
for thr in (STRONG, -2.0, -3.0):
    for kind in ("full", "pixel"):
        lb, n = label_events(z, thr, kind, MIN_FOOTPRINT_HA)
        if n == 0:
            sens.append({"threshold": thr, "connectivity": kind, "n_events": 0})
            continue
        flat = lb.reshape(T, -1)
        fp = [(flat == k).any(axis=0).sum() * px_ha for k in (1,)]
        foot_all = (lb > 0).any(axis=0).sum() * px_ha
        multi = sum(((lb == k).any(axis=(1, 2)).sum() > 1) for k in range(1, n + 1))
        sens.append({"threshold": thr, "connectivity": kind, "n_events": n,
                     "largest_footprint_ha": fp[0],
                     "largest_share_of_footprint": fp[0] / foot_all,
                     "share_events_multi_summer": multi / n})
sens = pd.DataFrame(sens)
sens.round(3).to_csv(TABLES / "events_sensitivity.csv", index=False)
print("\nSensitivity:")
print(sens.round(3).to_string(index=False))


# ---------------- 4b. patches within each summer (2-D) ----------------
# Shows whether the impact was many small patches or one connected area each year.
s8 = np.ones((3, 3), dtype=bool)
per_year = []
for t, yname in enumerate(years):
    strong2 = np.nan_to_num(z[t], nan=0.0) <= STRONG
    pl, npatch = ndimage.label(strong2, structure=s8)
    sizes = np.bincount(pl.ravel())[1:] * px_ha
    sizes = sizes[sizes >= MIN_FOOTPRINT_HA]
    per_year.append({"summer": yname, "n_patches": len(sizes),
                     "strong_area_ha": sizes.sum(),
                     "largest_patch_ha": sizes.max() if len(sizes) else 0,
                     "largest_patch_share": sizes.max() / sizes.sum() if len(sizes) else 0,
                     "median_patch_ha": np.median(sizes) if len(sizes) else 0})
per_year = pd.DataFrame(per_year)
per_year.round(3).to_csv(TABLES / "events_patches_per_summer.csv", index=False)
print("\nPatches within each summer (8-neighbour, >= %s ha):" % MIN_FOOTPRINT_HA)
print(per_year.round(3).to_string(index=False))


# ---------------- 5. write the label raster ----------------
prof = profile.copy()
prof.update(count=T, dtype="int32", nodata=0, compress="deflate")
with rasterio.open(OUT_TIF, "w", **prof) as dst:
    dst.write(lab.astype("int32"))
    for t in range(T):
        dst.set_band_description(t + 1, f"event_id_{years[t]}")


# ---------------- 6. figures ----------------
# 6a size distribution + start / duration
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
bins = np.logspace(np.log10(MIN_FOOTPRINT_HA), np.log10(ev["footprint_ha"].max() * 1.05), 25)
ax[0].hist(ev["footprint_ha"], bins=bins, color="#8c510a", edgecolor="white")
ax[0].set_xscale("log")
ax[0].set_xlabel("Event footprint (ha, log scale)"); ax[0].set_ylabel("Number of events")
ax[0].set_title("(a) Event size distribution")
cols = {1: "#fdd49e", 2: "#e6550d", 3: "#7f2704"}
for d, g in ev.groupby("summers_active"):
    ax[1].scatter(g["start"] + (d - 2) * 0.12, g["footprint_ha"], s=40,
                  color=cols.get(d, "k"), alpha=0.8, edgecolor="k", linewidth=0.3,
                  label=f"{d} summer{'s' if d > 1 else ''}")
ax[1].set_yscale("log"); ax[1].set_xticks(years)
ax[1].set_xlabel("Start summer"); ax[1].set_ylabel("Footprint (ha, log scale)")
ax[1].set_title("(b) Start and duration of events")
ax[1].legend(title="Active for", frameon=True)
fig.tight_layout()
fig.savefig(FIGURES / "fig6_event_sizes.png", dpi=200, facecolor="white")
plt.close(fig)

# 6b map: strong-decline patches in each summer, largest patch highlighted
park_outline = None
if PARK_FILES:
    park = pd.concat([gpd.read_file(f).to_crs(25832) for f in PARK_FILES])
    geom = park.union_all() if hasattr(park, "union_all") else park.unary_union
    park_outline = gpd.GeoSeries([geom], crs=25832).boundary
ext = (tr.c, tr.c + W * tr.a, tr.f + H * tr.e, tr.f)
cmap = ListedColormap(["#fdae6b", "#7f2704"])          # other patches, largest patch

fig, axes = plt.subplots(1, T, figsize=(6 * T, 6.6))
axes = np.atleast_1d(axes)
for t, ax in enumerate(axes):
    strong2 = np.nan_to_num(z[t], nan=0.0) <= STRONG
    pl, npatch = ndimage.label(strong2, structure=s8)
    show = np.full((H, W), np.nan)
    if npatch:
        sizes = np.bincount(pl.ravel())
        sizes[0] = 0
        small = sizes * px_ha < MIN_FOOTPRINT_HA
        show[(pl > 0) & ~small[pl]] = 0
        show[pl == sizes.argmax()] = 1
    ax.imshow(show, extent=ext, cmap=cmap, vmin=-0.5, vmax=1.5, interpolation="nearest")
    if park_outline is not None:
        park_outline.plot(ax=ax, color="black", linewidth=0.8)
    r = per_year.iloc[t]
    ax.set_title(f"Summer {years[t]}\n{int(r.n_patches)} patches; largest = "
                 f"{r.largest_patch_share:.0%} of strong area", fontsize=FONT + 1)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
    x0, y0 = ext[0] + 0.60 * (ext[1] - ext[0]), ext[2] + 0.05 * (ext[3] - ext[2])
    ax.add_patch(plt.Rectangle((x0, y0), 2500, 250, color="black"))
    ax.add_patch(plt.Rectangle((x0 + 2500, y0), 2500, 250, facecolor="white", edgecolor="black"))
    ax.text(x0, y0 + 500, "0", ha="center", fontsize=FONT - 1)
    ax.text(x0 + 5000, y0 + 500, "5 km", ha="center", fontsize=FONT - 1)
handles = [Patch(color="#7f2704", label="Largest connected patch"),
           Patch(color="#fdae6b", label=f"Other patches (≥ {MIN_FOOTPRINT_HA} ha)"),
           Line2D([0], [0], color="black", lw=1, label="National park boundary")]
leg = fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=FONT + 1, frameon=True,
                 title=f"Connected areas of strong NDMI decline (z ≤ {STRONG}, 8 neighbours)",
                 title_fontsize=FONT + 1, bbox_to_anchor=(0.5, -0.02))
leg.get_frame().set_edgecolor("black")
fig.suptitle("From scattered patches to a few large connected impact areas, 2018–2020",
             fontsize=FONT + 5, fontweight="bold")
fig.text(0.01, -0.06, "CRS: ETRS89 / UTM zone 32N (EPSG:25832). 100 m pixels, stable forest only.",
         fontsize=FONT - 2)
fig.tight_layout(rect=(0, 0.08, 1, 0.95))
fig.savefig(MAPS / "map8_impact_patches.png", dpi=250, bbox_inches="tight", facecolor="white")
plt.close(fig)

print(f"\nTables  -> {TABLES}")
print(f"Raster  -> {OUT_TIF}")
print(f"Figures -> {FIGURES / 'fig6_event_sizes.png'} and {MAPS / 'map8_impact_patches.png'}")
