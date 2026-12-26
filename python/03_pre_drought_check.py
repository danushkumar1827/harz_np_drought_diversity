"""
Step 5b: were high-heterogeneity cells already below normal before the drought? (runs locally)

Inputs : results/tables/cells_used.csv               (written by 02_analysis.py; run that first)
         data/raw/gee_exports/HarzNP_pre_drought_z_1km.csv   (gee/05_pre_drought_check.js)
Outputs: results/tables/pre_drought_correlations.csv, pre_drought_models.csv
         results/figures/fig5_pre_drought.png

Pre-drought condition per cell:
  pre_z_1517      mean of the median z 2015, 2016, 2017
  pre_strong_1617 mean share of pixels with z <= -1.5 in 2016 and 2017
(2013–2017 lie inside the 2000–2017 baseline, so these are in-sample anomalies.)

Test: refit the main model of 02_analysis.py with pre-drought condition added as a control
and compare the NDVI CV (and other diversity) coefficients with and without it.

Run from the repository root:   python python/03_pre_drought_check.py
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from config import TABLES, FIGURES, PRE_CSV

RESPONSES = ["z2018_median", "z2019_median", "z2020_median", "onset_mean"]
DIVERSITY = ["dNDVI", "ndvi_cv", "log_tex"]
CONTROLS = ["elev", "slope", "northness", "forest_frac", "share_naturdynamik"]

cells = pd.read_csv(TABLES / "cells_used.csv")
pre = pd.read_csv(PRE_CSV)
pre["pre_z_1517"] = pre[["z2015", "z2016", "z2017"]].mean(axis=1)
pre["pre_strong_1617"] = pre[["s2016", "s2017"]].mean(axis=1)
d = cells.merge(pre[["cell_id", "pre_z_1517", "pre_strong_1617", "z2017", "s2017"]]
                .rename(columns={"z2017": "pre_z2017", "s2017": "pre_s2017"}),
                on="cell_id", how="left")
print(f"Cells: {len(cells)} used in 02_analysis.py, {d['pre_z_1517'].notna().sum()} matched to pre-drought data")

# ---- 1. Correlations: diversity vs pre-drought condition ----
cols = DIVERSITY + ["pre_z_1517", "pre_strong_1617", "pre_z2017"] + RESPONSES
corr = d[cols].corr(method="spearman")
corr.to_csv(TABLES / "pre_drought_correlations.csv")
print("\nSpearman correlation of diversity with pre-drought condition:")
print(corr.loc[DIVERSITY, ["pre_z_1517", "pre_strong_1617", "pre_z2017"]].round(2).to_string())
print("\nSpearman correlation of pre-drought condition with later impact:")
print(corr.loc[["pre_z_1517", "pre_strong_1617"], RESPONSES].round(2).to_string())


# ---- 2. Main model with and without pre-drought control ----
def fit(df, response, predictors):
    sub = df.dropna(subset=[response] + predictors)
    X = (sub[predictors] - sub[predictors].mean()) / sub[predictors].std(ddof=0)
    X = sm.add_constant(X)
    return sm.WLS(sub[response], X, weights=sub["inpark_km2"]).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(sub["block"])[0]})


rows = []
specs = {"main": DIVERSITY + CONTROLS,
         "main_plus_pre_z": DIVERSITY + CONTROLS + ["pre_z_1517"],
         "main_plus_pre_strong": DIVERSITY + CONTROLS + ["pre_strong_1617"]}
for spec, preds in specs.items():
    for resp in RESPONSES:
        m = fit(d, resp, preds)
        ci = m.conf_int()
        for p in DIVERSITY + [q for q in preds if q.startswith("pre_")]:
            rows.append({"spec": spec, "response": resp, "predictor": p, "beta_std": m.params[p],
                         "ci_low": ci.loc[p, 0], "ci_high": ci.loc[p, 1], "p_value": m.pvalues[p],
                         "n": int(m.nobs), "r2": m.rsquared})
res = pd.DataFrame(rows)
res.to_csv(TABLES / "pre_drought_models.csv", index=False)

txt = res.assign(t=res.beta_std.round(2).astype(str) + np.where(res.p_value < 0.05, "*", ""))
for p in DIVERSITY + ["pre_z_1517", "pre_strong_1617"]:
    sub = txt[txt.predictor == p]
    print(f"\n{p}: standardised effect by model (* p<0.05)")
    print(sub.pivot_table(index="spec", columns="response", values="t", aggfunc="first").to_string())
print("\nR² by model:")
print(res.drop_duplicates(["spec", "response"]).pivot(index="spec", columns="response", values="r2")
      .round(3).to_string())

# ---- 3. Figure: NDVI CV vs pre-drought condition, and NDVI CV effect with/without control ----
fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
ax = axes[0]
sc = ax.scatter(d["ndvi_cv"], d["pre_z_1517"], c=d["z2019_median"], cmap="RdBu",
                vmin=-6, vmax=6, s=15 + 30 * d["inpark_km2"])
ax.axhline(0, color="grey", lw=0.6)
ax.set_xlabel("NDVI coefficient of variation, summer 2017")
ax.set_ylabel("Pre-drought condition: mean median z 2015–2017")
fig.colorbar(sc, ax=ax, label="Median z 2019")
ax = axes[1]
nd = res[res.predictor == "ndvi_cv"]
labels = {"main": "Main model", "main_plus_pre_z": "+ pre-drought z",
          "main_plus_pre_strong": "+ pre-drought share z ≤ -1.5"}
off = {"main": -0.2, "main_plus_pre_z": 0.0, "main_plus_pre_strong": 0.2}
col = {"main": "#2B5A6B", "main_plus_pre_z": "#C2742E", "main_plus_pre_strong": "#7A9E3B"}
for spec in specs:
    s = nd[nd.spec == spec].set_index("response").loc[RESPONSES]
    yy = np.arange(len(RESPONSES))[::-1] + off[spec]
    for yv, (_, r) in zip(yy, s.iterrows()):
        ax.plot([r.ci_low, r.ci_high], [yv, yv], color=col[spec], lw=1.5)
    ax.scatter(s.beta_std, yy, color=col[spec], s=20, label=labels[spec], zorder=3)
ax.axvline(0, color="black", lw=0.8)
ax.set_yticks(np.arange(len(RESPONSES))[::-1],
              ["Median z 2018", "Median z 2019", "Median z 2020", "Onset year"])
ax.set_xlabel("Standardised NDVI CV effect (95% CI)")
ax.legend(fontsize=8, loc="lower left")
fig.savefig(FIGURES / "fig5_pre_drought.png", dpi=200); plt.close(fig)
print(f"\nTables and fig5 written to {TABLES} and {FIGURES}")
