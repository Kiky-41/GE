"""Metrics for the alternative grammars (G1 Lag, G2 Growth, G3 Lag+Mean) vs baselines, same protocol."""
import sys, io, argparse, os
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
ap=argparse.ArgumentParser();ap.add_argument('--data',default=os.getenv('GE_DATA','data/history.xlsx'));ap.add_argument('--outputs',default=os.getenv('GE_OUTPUT_DIR','outputs'));a=ap.parse_args()
RES = Path(a.outputs); RES.mkdir(parents=True, exist_ok=True)
rf = pd.read_csv(RES / "rolling_forecasts.csv")
alt = pd.read_csv(RES / "rolling_forecasts_altgrammars.csv")
hist = pd.read_excel(a.data).iloc[:, :5]
hist.columns = ["Year", "Household", "Industry", "Commercial-Public", "Total"]
SER = ["Household", "Industry", "Commercial-Public", "Total"]
scale = {s: np.mean(np.abs(np.diff(hist.loc[hist.Year <= 2010, s].values))) for s in SER}

g1 = rf[rf.model == "GE"].assign(grammar="Lag")
ge = pd.concat([g1[alt.columns.intersection(g1.columns)], alt], ignore_index=True)
ge["model"] = "GE-" + ge.grammar
bl = rf[rf.model != "GE"].copy()
ge["err"] = ge.actual - ge.forecast; bl["err"] = bl.actual - bl.forecast

def metr(a, f, s):
    e = a - f
    return dict(MAE=np.mean(np.abs(e)), RMSE=np.sqrt(np.mean(e ** 2)), MAPE=100 * np.mean(np.abs(e) / a),
                sMAPE=100 * np.mean(2 * np.abs(e) / (np.abs(a) + np.abs(f))), MASE=np.mean(np.abs(e)) / scale[s])

def dm(e1, e2, h=1):
    d = e1 ** 2 - e2 ** 2; n = len(d); dbar = d.mean()
    gam = [np.sum((d[k:] - dbar) * (d[:n - k] - dbar)) / n for k in range(h)]
    v = (gam[0] + 2 * sum(gam[1:])) / n
    st = dbar / np.sqrt(v); k = np.sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)   # Harvey et al. correction (as forecast::dm.test)
    st *= k; p = 2 * stats.t.cdf(-abs(st), df=n - 1)
    return st, p

rows = []
for scen, sel in [("S1", lambda d: d[(d.h == 1) & (d.year >= 2006)]), ("S1x2020", lambda d: d[(d.h == 1) & (d.year.between(2006, 2019))]),
                  ("S3", lambda d: d[d.origin == 2010])]:
    for s in SER:
        for m, g in sel(ge[ge.series == s]).groupby("model"):
            per = [metr(r.actual.values, r.forecast.values, s) for _, r in g.groupby("run")]
            mean = {k: np.mean([p[k] for p in per]) for k in per[0]}
            ens = g.groupby(["year", "actual"], as_index=False).forecast.median()
            rows.append(dict(scenario=scen, series=s, model=m, **mean, SD_MAPE=np.std([p["MAPE"] for p in per], ddof=1),
                             ens_MAPE=metr(ens.actual.values, ens.forecast.values, s)["MAPE"]))
        for m, g in sel(bl[bl.series == s]).groupby("model"):
            rows.append(dict(scenario=scen, series=s, model=m, **metr(g.actual.values, g.forecast.values, s), SD_MAPE=0, ens_MAPE=np.nan))
M = pd.DataFrame(rows)
M.to_csv(RES / "metrics_altgrammars.csv", index=False)

# DM: each GE grammar ensemble vs baselines (one-step 2006-2020)
dmr = []
for s in SER:
    for gname in ["Lag", "Growth", "LagMean"]:
        g = ge[(ge.series == s) & (ge.grammar == gname) & (ge.h == 1) & (ge.year >= 2006)]
        ens = g.groupby(["year", "actual"], as_index=False).forecast.median().sort_values("year")
        e1 = (ens.actual - ens.forecast).values
        for m in ["Naive", "Drift", "ETS", "ARIMA", "LinearTrend"]:
            b = bl[(bl.series == s) & (bl.model == m) & (bl.h == 1) & (bl.year >= 2006)].set_index("year").loc[ens.year]
            st, p = dm(e1, b.err.values); dmr.append(dict(series=s, grammar=gname, vs=m, DM=st, p=p))
D = pd.DataFrame(dmr); D.to_csv(RES / "dm_tests_altgrammars.csv", index=False)

# by horizon
byh = pd.concat([ge.assign(ape=100 * ge.err.abs() / ge.actual).groupby(["series", "model", "h"]).ape.mean(),
                 bl.assign(ape=100 * bl.err.abs() / bl.actual).groupby(["series", "model", "h"]).ape.mean()])
byh.reset_index().to_csv(RES / "ape_by_horizon_altgrammars.csv", index=False)

pd.set_option("display.width", 250)
for scen in ["S1", "S1x2020", "S3"]:
    t = M[M.scenario == scen].pivot(index="model", columns="series", values="MAPE")[SER]
    t["mean"] = t.mean(axis=1); e = M[M.scenario == scen].pivot(index="model", columns="series", values="ens_MAPE")[SER]
    print(f"\n==== {scen} MAPE (GE: mean of runs) ====\n", t.sort_values("mean").round(2))
    print("ensemble median:\n", e.dropna().round(2))
    sd = M[M.scenario == scen].pivot(index="model", columns="series", values="SD_MAPE")[SER]
    print("SD:\n", sd.loc[sd.index.str.startswith("GE")].round(2))
print("\n==== DM p-values (GE ensemble vs; negative DM = GE better) ====")
print(D.assign(v=D.DM.round(2).astype(str) + " (" + D.p.round(3).astype(str) + ")").pivot(index=["series", "grammar"], columns="vs", values="v"))
print("\n==== h=10 APE ====")
print(byh.xs(10, level="h").unstack(0)[SER].round(1))
print("\n==== Top expressions ====")
for gname in ["Growth", "LagMean"]:
    x = alt[alt.grammar == gname].drop_duplicates(["series", "origin", "run"])
    print(gname, x.expr.value_counts().head(8).to_dict(), "median cplx", x.complexity.median())
lt = pd.read_csv(RES / "longterm_GE_altgrammars_bootstrap.csv")
print("\n==== 2050 ====")
for gname, g in lt.groupby("grammar"):
    y = g[g.year == 2050]
    print(gname, "median", round(y.forecast.median()), "run-range", round(y.forecast.quantile(.025)), round(y.forecast.quantile(.975)),
          "boot med lo/hi", round(y.blo.median()), round(y.bhi.median()), "exprs", g.drop_duplicates("run").expr.value_counts().head(4).to_dict())
