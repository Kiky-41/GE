# GE-Energy-Forecasting

Code accompanying **“Grammatical Evolution for Short- and Long-Term Electricity Consumption Forecasting in Indonesia”**.

**Authors:** Jangkung Raharjo; Suyanto; Inung Wijayanto; Rifki Rahman Nur Ikhsan; Jaspar Hasudungan; Ardiansyah Ramadhan  
**Venue:** IJTech, accepted  
**DOI:** No DOI yet.

## Abstract

Reliable forecasts of electricity consumption are a prerequisite for capacity expansion and energy policy planning in Indonesia, where consumption grew by 5.4% in 2023 and 6.2% in 2024. This study evaluates grammatical evolution (GE), a grammar-based genetic programming method that evolves explicit forecasting equations, for short- and long-term forecasting of annual electricity consumption in the household, industrial and commercial-public sectors and in total, using PLN statistics from 1989 to 2020 and a final holdout of 2021–2025. To exclude information leakage, all models were assessed with a strict rolling-origin design (training 1989–T, forecasting T+1 to T+10, T = 2005–2019) in which target-year observations never enter fitness evaluation or model selection. GE was constrained by a maximum derivation depth and a parsimony-penalised fitness (MAPE + λ·complexity), run ten times per origin, and benchmarked against naïve, drift, exponential smoothing (ETS), ARIMA, linear trend and four growth-persistence models. For one-year-ahead forecasts of total consumption (2006–2020), GE achieved a MAPE of 3.10 ± 0.22%, outperforming the naïve (5.41%) and linear trend (7.84%) forecasts but not ARIMA (2.35%), ETS (2.63%) or drift (2.52%). Across complete ten-year paths, GE averaged 10.69% against 10.81% for ARIMA, but the difference was not statistically significant and persistence of the third or fifth lagged growth rate was more accurate. GE was clearly better than ARIMA for total consumption over ten-year paths (8.14% vs 13.55%, p = 0.044) and the most accurate standard benchmark in the 2021–2025 holdout for that series (5.15% vs 6.46–7.60%). The evolved predictors were compact and interpretable, typically reusing one recent annual growth rate. The GE ensemble projects total consumption of about 628 TWh in 2050. GE is therefore a transparent and competitive, but not superior, alternative to standard statistical methods for forecasting annual national electricity consumption.

## Method

Canonical model evolves annual growth rather than consumption level. For each rolling origin `T = 2005,…,2019`, models train only on `1989–T` and recursively forecast up to ten unseen years. Ten seeded GE runs are evaluated per origin; long-term projection uses 30 runs. Benchmarks are naïve, drift, ETS, ARIMA, linear trend, and `GP-r1`, `GP-r3`, `GP-r5`, and `GP-mean` growth persistence.

GE settings: population 200; 150 generations; elitism 2; maximum derivation depth 5; maximum 3 wraps; parsimony λ = 0.05. Expressions use `r1,…,r5`, constants `0.01, 0.02, 0.03, 0.05, 0.10, 0.50, 0.90`, arithmetic, and `sin`, `cos`, `tan`, `exp`.

## Formulations and notation

Grammar is `G = (NT, T, S, P)`, where `NT` is non-terminals, `T` terminals, `S` start symbol, and `P` production rules. A codon selects a production by modulo mapping.

```text
g(t) = f(r1, r2, r3, r4, r5)
rk   = y(t-k) / y(t-k-1) - 1
ŷ(t) = y(t-1) [1 + g(t)]
F(e) = MAPE_train(e) + λ C(e),  λ = 0.05
```

`C(e)` counts expression symbols. Non-finite expressions receive high cost. Multi-step forecasts append each predicted level and recompute growth features.

```text
APE   = 100 |y - ŷ| / y
MAPE  = mean(APE)
MAE   = mean(|y - ŷ|)
RMSE  = sqrt(mean((y - ŷ)²))
sMAPE = 100 mean(2|y - ŷ| / (|y| + |ŷ|))
MASE  = MAE / q
```

`q` is one-step naïve in-sample MAE over 1989–2010.

## Input schema

Data are intentionally not distributed. Supply files through CLI arguments or environment variables.

Historical workbook (`GE_DATA`, default `data/history.xlsx`), sheet `Sheet1`:

| Column | Meaning |
|---|---|
| `Tahun` | Year, 1989–2020 |
| `Rumah Tangga` | Household consumption, GWh |
| `Industri` | Industrial consumption, GWh |
| `Usaha dan Umum` | Commercial-public consumption, GWh |
| `Total` | Total consumption, GWh |

Holdout CSV (`GE_HOLDOUT`, default `data/holdout.csv`):

```text
Year,Household,Industry,Commercial-Public,Total
```

Years must be 2021–2025; values use GWh. Analysis script also accepts canonical supplementary workbook via `--supplementary` or `GE_SUPPLEMENTARY`.

## Results

### Scenario 1 — one-year ahead, 2006–2020

MAPE (%); GE reports mean ± sample SD across ten runs.

| Series | GE | ARIMA | ETS | Drift | Naïve | Linear |
|---|---:|---:|---:|---:|---:|---:|
| Household | 3.19 ± 0.33 | 2.81 | 2.77 | 3.17 | 6.44 | 10.50 |
| Industry | 3.95 ± 0.23 | 3.87 | 4.67 | 3.88 | 5.30 | 4.85 |
| Commercial-public | 3.52 ± 0.14 | 2.99 | 2.69 | 3.77 | 6.97 | 13.87 |
| Total | 3.10 ± 0.22 | 2.35 | 2.63 | 2.52 | 5.41 | 7.84 |

GE beat naïve and linear trend descriptively for every series, but not stronger total-series benchmarks. Total DM p-values versus naïve, drift, ETS, ARIMA, and linear trend were `0.141`, `0.183`, `0.166`, `0.072`, and `0.002`; only linear trend differed at 5%.

### Scenario 2 — consecutive years with APE below 1%

From origin 2010, no model stayed below 1% beyond first year. GE means were 0.3 years for household, 0 for industry, 0 for commercial-public, and 0.7 for total. Total APE rose from 3.1% at `h=1` to 12.3% at `h=10`; corresponding ARIMA values were 2.4% and 20.7%.

### Scenario 3 — complete ten-year paths

MAPE (%) over six complete origins, 2005–2010:

| Series | GE | ARIMA | ETS | Drift | GP-r3 | GP-r5 |
|---|---:|---:|---:|---:|---:|---:|
| Household | 12.67 | 16.00 | 16.58 | 17.35 | 7.42 | 8.11 |
| Industry | 6.91 | 7.63 | 10.69 | 7.86 | 8.86 | 6.47 |
| Commercial-public | 15.03 | 6.08 | 5.95 | 17.42 | 16.78 | 15.71 |
| Total | 8.14 | 13.55 | 15.18 | 13.67 | 5.98 | 6.95 |
| Mean | 10.69 | 10.81 | 12.10 | 14.08 | 9.76 | 9.31 |

Pooled GE–ARIMA mean APE differential was −0.127 percentage points: Harvey-corrected DM = −0.122, `p = 0.903`, origin-block bootstrap 95% interval `[−1.616, 1.306]`. GE beat ARIMA for total (`p = 0.044`), while ARIMA beat GE for commercial-public (`p < 0.001`). Pooled GE beat drift (`p = 0.005`) and GP-mean (`p < 0.001`), but not ETS (`p = 0.177`), GP-r3 (`p = 0.131`), or GP-r5 (`p = 0.397`). Six overlapping paths and multiple comparisons require caution.

For origin 2010 alone, GE MAPE was 13.88 ± 3.42% household, 7.10 ± 5.80% industry, 19.42 ± 5.12% commercial-public, and 5.17 ± 1.15% total. Total ensemble median was 4.87%.

### Final holdout — 2021–2025

| Model | Household | Industry | Commercial-public | Total | Mean |
|---|---:|---:|---:|---:|---:|
| GE | 13.28 | 5.93 | 34.25 | 5.15 | 14.65 |
| GP-r5 | 2.37 | 6.97 | 9.99 | 3.05 | 5.59 |
| ARIMA | 8.58 | 12.18 | 15.34 | 7.04 | 10.79 |
| ETS | 4.22 | 8.77 | 22.29 | 6.46 | 10.43 |
| Drift | 2.06 | 12.18 | 12.76 | 7.60 | 8.65 |

GE was best among five standard benchmarks for total and industry, but weak for household and commercial-public. GP-r5 remained better overall.

### Projection to 2050

| Year | GE median [between-run band] | ARIMA [95% PI] |
|---|---:|---:|
| 2030 | 342.7 [293.2–436.5] TWh | 320.1 [264.9–375.3] TWh |
| 2040 | 476.4 [298.9–782.3] TWh | 396.6 [272.8–520.4] TWh |
| 2050 | 627.9 [279.2–1402.1] TWh | 473.0 [264.9–681.2] TWh |

GE band measures variation across evolved structures, not calibrated prediction uncertainty. Residual-bootstrap 2050 interval was 63.5–2558.7 TWh. Projection omits GDP, population, prices, electrification, and policy; treat as baseline scenario.

## Statistical tests

One-step comparisons use Diebold–Mariano tests with squared-error loss. Ten-year comparisons use Harvey-corrected DM tests on APE differentials with HAC autocovariances through lag 9, plus 5,000-resample origin-block bootstrap. ADF and KPSS test stationarity; Ljung–Box tests ARIMA residuals; Bai–Perron tests growth-rate breaks. Breaks appeared after 1997 for household, industry, and total, not commercial-public.

## Run

Python 3.11 and R 4.6.1 were used for reported results.

```bash
python -m pip install -r requirements.txt
Rscript -e 'install.packages(c("gramEvol", "forecast", "readxl"))'
Rscript R/revision_R1_grammars.R data/history.xlsx outputs
python python/promote_growth_GE.py --data data/history.xlsx --outputs outputs
python python/revision_R1_altgrammar_metrics.py --data data/history.xlsx --outputs outputs
Rscript R/revision_R2_post1997.R data/history.xlsx outputs
Rscript R/revision_R2_holdout.R data/history.xlsx outputs data/holdout.csv
python python/revision_R2_analysis.py --supplementary data/supplementary.xlsx --outputs outputs
python tests/test_metrics.py
```

Set `QUICK=1` for reduced post-1997 runs. Full GE search is compute-intensive. Generated files stay in `outputs/`, which Git ignores.

## Repository contents

```text
R/       canonical GE, post-1997, and holdout experiments
python/  canonical promotion, metrics, and statistical analysis
outputs/ generated output location (not versioned)
tests/   dependency-free metric self-check
```

No datasets, publication files, reviewer correspondence, generated results, or figures are included.

## License

Code and documentation: [Creative Commons Attribution 4.0 International](LICENSE).
