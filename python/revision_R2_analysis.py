"""Revision R2 (EECE-8694): (A) Table 5 per-run check, (B) growth-persistence baselines + DM tests on 10-year paths,
(C) full-history vs post-1997 training. Inputs: R1 Supplementary (canonical R1 forecasts) + ../Round 2/results/rolling_forecasts_post1997.csv
Run: python3 revision_R2_analysis.py  -> ../Round 2/results/*.csv, r2_numbers.json"""
import argparse, os, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ap=argparse.ArgumentParser();ap.add_argument('--supplementary',default=os.getenv('GE_SUPPLEMENTARY','data/supplementary.xlsx'));ap.add_argument('--outputs',default=os.getenv('GE_OUTPUT_DIR','outputs'));a=ap.parse_args()
OUT = Path(a.outputs); OUT.mkdir(parents=True, exist_ok=True)
X = pd.read_excel(a.supplementary, sheet_name=None)
rf = X["S1_forecasts"]; hist = X["Data"]
SER = ["Household", "Industry", "Commercial-Public", "Total"]; years = hist.Year.values
N = {}

# ---------- (A) Table 5 per-run check (origin 2010) ----------
s3 = rf[(rf.model == "GE") & (rf.origin == 2010)].groupby(["series", "run"]).agg(MAPE=("ape", "mean"), expr=("expr", "first")).reset_index()
s3.to_csv(OUT / "table5_GE_runs_origin2010.csv", index=False)
N["table5_runs"] = {s: {"mapes": g.MAPE.round(2).tolist(), "exprs": g.expr.tolist(), "mean": round(g.MAPE.mean(), 2),
                        "sd": round(g.MAPE.std(ddof=1), 2)} for s, g in s3.groupby("series")}

# ---------- (B1) growth-persistence baselines, same rolling-origin protocol ----------
def r(y, k):  # lagged growth rate r_k at the next position
    return y[-k] / y[-k - 1] - 1
rows = []
for s in SER:
    y_all = hist[s].values
    for T in range(2005, 2020):
        ntr = int(np.where(years == T)[0][0]) + 1; h = min(10, len(y_all) - ntr); ytr = list(y_all[:ntr])
        cagr = (ytr[-1] / ytr[0]) ** (1 / (len(ytr) - 1)) - 1
        for name in ["GP-r1", "GP-r3", "GP-r5", "GP-mean"]:
            y = ytr.copy()
            for k in range(h):          # recursive, like GE: yhat = y(t-1) * (1 + g)
                g = cagr if name == "GP-mean" else r(y, int(name[-1]))
                y.append(y[-1] * (1 + g))
            for k in range(h):
                a = y_all[ntr + k]
                rows.append(dict(series=s, origin=T, run=np.nan, h=k + 1, year=T + k + 1, actual=a, model=name,
                                 forecast=y[ntr + k], ape=100 * abs(a - y[ntr + k]) / a))
gp = pd.DataFrame(rows); gp.to_csv(OUT / "rolling_forecasts_growth_persistence.csv", index=False)
cols = ["series", "origin", "run", "h", "year", "actual", "model", "forecast", "ape"]
al = pd.concat([rf[cols], gp[cols]], ignore_index=True)

def per_model(d):  # GE: metric per run then mean; others deterministic
    return d.groupby(["series", "model", "run"], dropna=False).ape.mean().groupby(["series", "model"]).mean().unstack(0)[SER]
one = per_model(al[(al.h == 1) & (al.year >= 2006)])
path = per_model(al[al.origin <= 2010])          # complete 10-year paths, origins 2005-2010
s3m = per_model(al[al.origin == 2010])
for t in (one, path, s3m): t["mean"] = t[SER].mean(axis=1)
pd.concat({"one_step_2006_2020": one, "paths_2005_2010": path, "origin_2010": s3m}).round(2).to_csv(OUT / "metrics_with_growth_persistence.csv")
N["one_step"] = one.round(2).to_dict(); N["paths"] = path.round(2).to_dict(); N["origin2010"] = s3m.round(2).to_dict()

# ---------- (B2) DM tests on complete 10-year paths (run-averaged GE APE vs each model) ----------
def dm(d, h):
    """Harvey-corrected DM on loss differential d (HAC through lag h-1), t(n-1) reference."""
    d = np.asarray(d, float); n = len(d); m = d.mean()
    gam = [np.sum((d[k:] - m) * (d[:n - k] - m)) / n for k in range(h)]
    v = (gam[0] + 2 * sum(gam[1:])) / n
    if v <= 0: v = gam[0] / n                    # fall back to lag-0 variance if HAC variance non-positive
    st = m / np.sqrt(v) * np.sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)
    return st, 2 * stats.t.cdf(-abs(st), df=n - 1)
P = al[al.origin <= 2010]
# GE loss = APE averaged over the 10 runs at each (series, origin, h): expected loss of one GE run, consistent with Table 6 means
ge = P[P.model == "GE"].groupby(["series", "origin", "h", "year", "actual"], as_index=False).ape.mean()
key = ["series", "origin", "h"]
dmr = []; rng = np.random.default_rng(2026)
for m in ["ARIMA", "ETS", "Drift", "GP-r1", "GP-r3", "GP-r5", "GP-mean"]:
    b = P[P.model == m][key + ["ape"]]
    j = ge[key + ["ape"]].merge(b, on=key, suffixes=("_ge", "_b")).sort_values(key)
    j["d"] = j.ape_ge - j.ape_b                  # loss = APE; negative = GE better
    for s in SER + ["Pooled"]:
        if s == "Pooled":
            dd = j.groupby(["origin", "h"]).d.mean()   # average across series, ordered by origin then h
        else:
            dd = j[j.series == s].set_index(["origin", "h"]).d
        st, p = dm(dd.values, 10)
        # origin-block bootstrap of the mean differential (resample the 6 origins)
        orig = dd.index.get_level_values(0).unique().values
        bm = [np.mean(np.concatenate([dd.xs(o, level=0).values for o in rng.choice(orig, len(orig))])) for _ in range(5000)]
        dmr.append(dict(series=s, vs=m, mean_d=dd.mean(), DM=st, p=p, boot_lo=np.percentile(bm, 2.5), boot_hi=np.percentile(bm, 97.5)))
D = pd.DataFrame(dmr); D.to_csv(OUT / "dm_tests_10year_paths.csv", index=False)
N["dm_paths"] = D.round(3).to_dict("records")

# ---------- (C) full history vs post-1997 training ----------
pf = OUT / "rolling_forecasts_post1997.csv"
if pf.exists():
    q = pd.read_csv(pf).assign(model="GE-1998")
    cmp_ = pd.concat([al[al.model == "GE"][cols], q[cols]])
    c1 = per_model(cmp_[(cmp_.h == 1) & (cmp_.year >= 2006)]); c2 = per_model(cmp_[cmp_.origin <= 2010]); c3 = per_model(cmp_[cmp_.origin == 2010])
    for t in (c1, c2, c3): t["mean"] = t[SER].mean(axis=1)
    pd.concat({"one_step": c1, "paths": c2, "origin_2010": c3}).round(2).to_csv(OUT / "post1997_comparison.csv")
    sd1 = cmp_[(cmp_.h == 1) & (cmp_.year >= 2006)].groupby(["series", "model", "run"]).ape.mean().groupby(["series", "model"]).std().unstack(0)
    N["post1997"] = {"one_step": c1.round(2).to_dict(), "one_step_sd": sd1.round(2).to_dict(), "paths": c2.round(2).to_dict(), "origin2010": c3.round(2).to_dict()}
    N["post1997_top_expr"] = q.drop_duplicates(["series", "origin", "run"]).expr.value_counts().head(6).to_dict()

json.dump(N, open(OUT / "r2_numbers.json", "w"), indent=1, default=float)
pd.set_option("display.width", 250)
print(s3[s3.series == "Industry"].to_string())
for k, t in [("ONE-STEP", one), ("PATHS 2005-2010", path), ("ORIGIN 2010", s3m)]: print("\n==", k, "\n", t.round(2))
print(D.round(3).to_string())
if "post1997" in N: print(json.dumps(N["post1997"], indent=0), N["post1997_top_expr"])
