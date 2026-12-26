"""
Step 4: does pre-drought forest diversity relate to drought impact? (runs locally)

Input : data/processed/HarzNP_cells.csv          (from 01_build_cell_table.py)
Output: results/tables/  model_coefficients.csv, model_fit.csv, spearman_correlations.csv,
                         vif.csv, cells_used.csv
        results/figures/ fig1_correlations.png, fig2_coefficients.png,
                         fig3_scatter_dNDVI.png, fig4_maps.png

Design
- Unit: 1 km cell; cells with < MIN_INPARK_KM2 park area or < 25 valid 100 m pixels are dropped.
- Responses (impact): median z 2018, median z 2019, median z 2020, mean onset year.
- Diversity predictors (pre-drought, 2017): dNDVI (leaf-type proxy, higher = more deciduous),
  NDVI coefficient of variation (spectral heterogeneity), log NIR texture (GLCM contrast).
- Controls: elevation, slope, northness, stable-forest fraction, Naturdynamikzone share.
- Weighted least squares (weights = in-park area), all predictors standardised (z-scores),
  standard errors clustered by 5 km spatial blocks; Moran's I of residuals as a check.
- Sensitivity: broadleaf share (threshold 0.15) instead of dNDVI; without texture; unweighted;
  with a linear spatial trend (x, y, x*y) added to absorb large-scale spatial structure.

Run from the repository root:   python python/02_analysis.py
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from config import CELL_TABLE, TABLES, FIGURES, MIN_INPARK_KM2, MIN_PX, GRID

BLOCK = 5000          # spatial block size (m) for clustered standard errors
N_PERM = 999          # permutations for Moran's I
RNG = np.random.default_rng(42)

RESPONSES = {
    "z2018_median": "Median z 2018",
    "z2019_median": "Median z 2019",
    "z2020_median": "Median z 2020",
    "onset_mean": "Onset year (mean)",
}
DIVERSITY = {"dNDVI": "Leaf type (dNDVI)", "ndvi_cv": "Spectral heterogeneity (NDVI CV)",
             "log_tex": "NIR texture (log GLCM contrast)"}
CONTROLS = {"elev": "Elevation", "slope": "Slope", "northness": "Northness",
            "forest_frac": "Stable-forest fraction", "share_naturdynamik": "Naturdynamikzone share"}

labels_short = {"dNDVI": "Leaf type (dNDVI / broadleaf share)", "ndvi_cv": "NDVI CV",
                "log_tex": "Texture"}

# ---------------- data ----------------
d = pd.read_csv(CELL_TABLE)
n_all = len(d)
d = d[(d["inpark_km2"] >= MIN_INPARK_KM2) & (d["n_px"] >= MIN_PX)].copy()
d["log_tex"] = np.log(d["B8_contrast_mean"])
d["block"] = (np.floor(d["x"] / BLOCK).astype(int).astype(str) + "_" +
              np.floor(d["y"] / BLOCK).astype(int).astype(str))
print(f"Cells: {n_all} in table, {len(d)} used (in-park >= {MIN_INPARK_KM2} km², >= {MIN_PX} pixels); "
      f"{d['block'].nunique()} spatial blocks of {BLOCK // 1000} km")
d["x_km"], d["y_km"] = d["x"] / 1000, d["y"] / 1000
d["xy_km"] = (d["x_km"] - d["x_km"].mean()) * (d["y_km"] - d["y_km"].mean())
d.to_csv(TABLES / "cells_used.csv", index=False)


def standardise(df, cols):
    return (df[cols] - df[cols].mean()) / df[cols].std(ddof=0)


def morans_i(resid, x, y, band=1.5 * GRID):
    """Moran's I with binary distance-band weights (neighbours within `band` m), permutation p."""
    xy = np.column_stack([x, y])
    dist = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
    w = ((dist > 0) & (dist <= band)).astype(float)
    keep = w.sum(1) > 0
    w, r = w[keep][:, keep], resid[keep] - resid[keep].mean()

    def stat(v):
        return (len(v) / w.sum()) * (v @ w @ v) / (v @ v)

    obs = stat(r)
    perm = np.array([stat(RNG.permutation(r)) for _ in range(N_PERM)])
    p = (np.sum(perm >= obs) + 1) / (N_PERM + 1) if obs >= 0 else (np.sum(perm <= obs) + 1) / (N_PERM + 1)
    return obs, p


def fit(df, response, predictors, weighted=True):
    sub = df.dropna(subset=[response] + predictors)
    X = sm.add_constant(standardise(sub, predictors))
    w = sub["inpark_km2"] if weighted else np.ones(len(sub))
    m = sm.WLS(sub[response], X, weights=w).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(sub["block"])[0]})
    mi, mp = morans_i(m.resid.values, sub["x"].values, sub["y"].values)
    return m, sub, mi, mp


def vif(df, cols):
    X = standardise(df.dropna(subset=cols), cols).values
    out = {}
    for i, c in enumerate(cols):
        others = np.delete(X, i, axis=1)
        beta, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(X)), others]), X[:, i], rcond=None)
        resid = X[:, i] - np.column_stack([np.ones(len(X)), others]) @ beta
        r2 = 1 - resid.var() / X[:, i].var()
        out[c] = 1 / (1 - r2)
    return pd.Series(out, name="VIF")


# ---------------- 1. correlations and collinearity ----------------
corr_cols = list(RESPONSES) + list(DIVERSITY) + list(CONTROLS) + ["bl_015"]
corr = d[corr_cols].corr(method="spearman")
corr.to_csv(TABLES / "spearman_correlations.csv")
main_preds = list(DIVERSITY) + list(CONTROLS)
v = vif(d, main_preds)
v.to_csv(TABLES / "vif.csv")
print("\nVIF (main model predictors):\n" + v.round(2).to_string())

# ---------------- 2. models ----------------
specs = {
    "main": (main_preds, True),
    "broadleaf_share_015": (["bl_015", "ndvi_cv", "log_tex"] + list(CONTROLS), True),
    "no_texture": (["dNDVI", "ndvi_cv"] + list(CONTROLS), True),
    "unweighted": (main_preds, False),
    "spatial_trend": (main_preds + ["x_km", "y_km", "xy_km"], True),
}
coef_rows, fit_rows = [], []
for spec, (preds, weighted) in specs.items():
    for resp in RESPONSES:
        m, sub, mi, mp = fit(d, resp, preds, weighted)
        ci = m.conf_int()
        for p in preds:
            coef_rows.append({"spec": spec, "response": resp, "predictor": p,
                              "beta_std": m.params[p], "ci_low": ci.loc[p, 0], "ci_high": ci.loc[p, 1],
                              "p_value": m.pvalues[p]})
        fit_rows.append({"spec": spec, "response": resp, "n": int(m.nobs), "r2": m.rsquared,
                         "adj_r2": m.rsquared_adj, "morans_I_resid": mi, "morans_p": mp})
coefs = pd.DataFrame(coef_rows)
fits = pd.DataFrame(fit_rows)
coefs.to_csv(TABLES / "model_coefficients.csv", index=False)
fits.to_csv(TABLES / "model_fit.csv", index=False)

print("\nModel fit:\n" + fits.round(3).to_string(index=False))
main = coefs[(coefs.spec == "main") & coefs.predictor.isin(DIVERSITY)]
print("\nMain model, diversity effects (change in response per 1 SD of predictor):\n" +
      main.pivot(index="predictor", columns="response", values="beta_std").round(3).to_string())
print("\np-values:\n" +
      main.pivot(index="predictor", columns="response", values="p_value").round(3).to_string())
for pred in ["dNDVI", "ndvi_cv", "log_tex"]:
    key = ["dNDVI", "bl_015"] if pred == "dNDVI" else [pred]
    sens = coefs[coefs.predictor.isin(key)]
    print(f"\n{labels_short[pred]} effect across specifications (beta; * p<0.05):")
    tab = sens.assign(txt=sens.beta_std.round(2).astype(str) + np.where(sens.p_value < 0.05, "*", ""))
    print(tab.pivot_table(index="spec", columns="response", values="txt", aggfunc="first").to_string())

# ---------------- 3. figures ----------------
labels = {**RESPONSES, **DIVERSITY, **CONTROLS, "bl_015": "Broadleaf share (dNDVI > 0.15)"}

# Fig 1: correlation matrix
fig, ax = plt.subplots(figsize=(9, 8))
im = ax.imshow(corr.values, cmap="RdBu_r", vmin=-1, vmax=1)
ax.set_xticks(range(len(corr)), [labels[c] for c in corr.columns], rotation=90, fontsize=8)
ax.set_yticks(range(len(corr)), [labels[c] for c in corr.index], fontsize=8)
for i in range(len(corr)):
    for j in range(len(corr)):
        ax.text(j, i, f"{corr.values[i, j]:.2f}", ha="center", va="center", fontsize=6)
fig.colorbar(im, ax=ax, shrink=0.7, label="Spearman ρ")
ax.set_title(f"Spearman correlations, {len(d)} cells")
fig.tight_layout(); fig.savefig(FIGURES / "fig1_correlations.png", dpi=200); plt.close(fig)

# Fig 2: standardised coefficients with 95% CI (main model)
mm = coefs[coefs.spec == "main"]
preds = list(DIVERSITY) + list(CONTROLS)
fig, axes = plt.subplots(1, len(RESPONSES), figsize=(14, 4.5), sharey=True)
for ax, resp in zip(axes, RESPONSES):
    s = mm[mm.response == resp].set_index("predictor").loc[preds]
    ypos = np.arange(len(preds))[::-1]
    colors = ["#2B5A6B" if p in DIVERSITY else "#999999" for p in preds]
    for yv, (_, r), col in zip(ypos, s.iterrows(), colors):
        ax.plot([r.ci_low, r.ci_high], [yv, yv], color=col, lw=1.5)
        ax.scatter([r.beta_std], [yv], color=col, zorder=3, s=20)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_title(RESPONSES[resp], fontsize=10)
    ax.set_yticks(ypos, [labels[p] for p in preds], fontsize=8)
    ax.set_xlabel("Standardised effect (95% CI)", fontsize=8)
fig.suptitle("Weighted regression, SE clustered by 5 km blocks (dark = diversity, grey = controls)", fontsize=10)
fig.tight_layout(); fig.savefig(FIGURES / "fig2_coefficients.png", dpi=200); plt.close(fig)

# Fig 3: impact vs leaf type, coloured by elevation
fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), sharex=True, layout="constrained")
for ax, resp in zip(axes, ["z2018_median", "z2019_median", "z2020_median"]):
    sc = ax.scatter(d["dNDVI"], d[resp], c=d["elev"], s=12 + 30 * d["inpark_km2"], cmap="viridis")
    ax.axhline(0, color="grey", lw=0.6)
    ax.set_xlabel("dNDVI (higher = more deciduous)")
    ax.set_ylabel(RESPONSES[resp])
fig.colorbar(sc, ax=axes, label="Elevation (m)")
fig.suptitle("Impact vs leaf-type proxy (point size = in-park area)", fontsize=10)
fig.savefig(FIGURES / "fig3_scatter_dNDVI.png", dpi=200); plt.close(fig)

# Fig 4: maps of cells (squares) for impact and diversity
fig, axes = plt.subplots(2, 3, figsize=(13, 8))
maps = [("z2018_median", "RdBu", (-3, 3)), ("z2019_median", "RdBu", (-6, 6)),
        ("z2020_median", "RdBu", (-15, 15)), ("dNDVI", "YlGn", None),
        ("ndvi_cv", "magma_r", None), ("log_tex", "cividis", None)]
for ax, (col, cmap, lim) in zip(axes.ravel(), maps):
    vmin, vmax = lim if lim else (d[col].quantile(0.02), d[col].quantile(0.98))
    sc = ax.scatter(d["x"] / 1000, d["y"] / 1000, c=d[col], cmap=cmap, vmin=vmin, vmax=vmax,
                    marker="s", s=38, edgecolors="none")
    ax.set_aspect("equal"); ax.set_title(labels[col], fontsize=9)
    ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(sc, ax=ax, shrink=0.8)
fig.suptitle("1 km cells, Harz National Park (EPSG:25832)", fontsize=10)
fig.tight_layout(); fig.savefig(FIGURES / "fig4_maps.png", dpi=200); plt.close(fig)

print(f"\nTables written to {TABLES}\nFigures written to {FIGURES}")
