# GE

**Grammatical Evolution for Short- and Long-Term Electricity Consumption Forecasting in Indonesia**

Jangkung Raharjo · Suyanto · Inung Wijayanto · Rifki Rahman Nur Ikhsan · Jaspar Hasudungan · Ardiansyah Ramadhan

*International Journal of Technology (IJTech), accepted, 2026*

No DOI assigned yet.

Grammatical evolution of annual growth-rate equations for Indonesian electricity consumption, benchmarked against ARIMA, ETS, drift, naive, linear trend and growth-persistence models over rolling origins and a 2021–2025 holdout.

## Abstract

Reliable forecasts of electricity consumption are a prerequisite for capacity expansion and energy policy planning in Indonesia, where consumption grew by 5.4% in 2023 and 6.2% in 2024. This study evaluates grammatical evolution (GE), a grammar-based genetic programming method that evolves explicit forecasting equations, for short- and long-term forecasting of annual electricity consumption in the household, industrial and commercial-public sectors and in total, using PLN statistics from 1989 to 2020 and a final holdout of 2021–2025. To exclude information leakage, all models were assessed with a strict rolling-origin design (training 1989–T, forecasting T+1 to T+10, T = 2005–2019) in which target-year observations never enter fitness evaluation or model selection. GE was constrained by a maximum derivation depth and a parsimony-penalised fitness (MAPE + λ·complexity), run ten times per origin, and benchmarked against naive, drift, exponential smoothing (ETS), ARIMA, linear trend and four growth-persistence models. For one-year-ahead forecasts of total consumption (2006–2020), GE achieved a MAPE of 3.10 ± 0.22%, outperforming the naive (5.41%) and linear trend (7.84%) forecasts but not ARIMA (2.35%), ETS (2.63%) or drift (2.52%). Across complete ten-year paths, GE averaged 10.69% against 10.81% for ARIMA, but the difference was not statistically significant and persistence of the third or fifth lagged growth rate was more accurate. GE was clearly better than ARIMA for total consumption over ten-year paths (8.14% vs 13.55%, p = 0.044) and the most accurate standard benchmark in the 2021–2025 holdout for that series (5.15% vs 6.46–7.60%). The evolved predictors were compact and interpretable, typically reusing one recent annual growth rate. The GE ensemble projects total consumption of about 628 TWh in 2050. GE is therefore a transparent and competitive, but not superior, alternative to standard statistical methods for forecasting annual national electricity consumption.

## Proposed method

The canonical model evolves annual growth rather than consumption level. For each rolling origin `T = 2005,…,2019`, models train only on `1989–T` and recursively forecast up to ten unseen years. Ten seeded GE runs are evaluated per origin; the long-term projection uses 30 runs. Benchmarks are naive, drift, ETS, ARIMA, linear trend, and `GP-r1`, `GP-r3`, `GP-r5`, and `GP-mean` growth persistence.

GE settings: population 200; 150 generations; rank-based selection; single-point crossover on every non-elite offspring; mutation probability 1/31 per codon, dampened over generations; elitism 2; maximum derivation depth 5; maximum 3 wraps; parsimony λ = 0.05. Expressions use `r1,…,r5`, constants `0.01, 0.02, 0.03, 0.05, 0.10, 0.50, 0.90`, arithmetic, and `sin`, `cos`, `tan`, `exp`.

### Notation

Grammar is $G=(N,T,S,P)$: non-terminals $N$, terminals $T$, start symbol $S$, productions $P$. A codon selects a production by modulo mapping. GE evolves the annual growth rate, and the level is rebuilt recursively:

$$g(t)=f\left(r_1,\dots,r_5\right),\qquad r_k=\frac{y(t-k)}{y(t-k-1)}-1$$

$$\hat y(t)=y(t-1)\left[1+g(t)\right]$$

$$\hat y(T+h)=\hat y(T+h-1)\left[1+g(T+h)\right]$$

Fitness is one-step training MAPE plus a parsimony penalty:

$$F(e)=\mathrm{MAPE}_{\mathrm{train}}(e)+\lambda C(e),\qquad \lambda=0.05$$

| Symbol | Meaning |
|---|---|
| $y(t)$ | observed annual consumption (GWh) |
| $\hat y(t)$ | forecast consumption (GWh) |
| $g(t)$ | evolved annual growth rate |
| $r_1,\dots,r_5$ | lagged growth rates used as terminals |
| $e$ | evolved expression |
| $C(e)$ | symbol count of $e$ |
| $\lambda$ | complexity penalty per symbol |

Non-finite expressions receive a high cost. Accuracy measures over $n$ forecasts:

$$\mathrm{APE}_i=100\frac{\left|y_i-\hat y_i\right|}{y_i},\qquad \mathrm{MAPE}=\frac{1}{n}\sum_{i=1}^{n}\mathrm{APE}_i$$

$$\mathrm{MAE}=\frac{1}{n}\sum_{i=1}^{n}\left|y_i-\hat y_i\right|,\qquad \mathrm{RMSE}=\sqrt{\frac{1}{n}\sum_{i=1}^{n}\left(y_i-\hat y_i\right)^2}$$

$$\mathrm{sMAPE}=\frac{100}{n}\sum_{i=1}^{n}\frac{2\left|y_i-\hat y_i\right|}{\left|y_i\right|+\left|\hat y_i\right|},\qquad \mathrm{MASE}=\frac{\mathrm{MAE}}{q}$$

where $q$ is the one-step naive in-sample MAE over the training window. The grammar productions are

$$\langle expr\rangle ::= \langle expr\rangle\langle op\rangle\langle expr\rangle \mid \langle pre\rangle(\langle expr\rangle) \mid \langle var\rangle \mid \langle const\rangle$$

$$\langle op\rangle ::= + \mid - \mid \times \mid /,\qquad \langle pre\rangle ::= \sin \mid \cos \mid \tan \mid \exp$$

$$\langle var\rangle ::= r_1 \mid r_2 \mid r_3 \mid r_4 \mid r_5,\qquad \langle const\rangle ::= 0.01 \mid 0.02 \mid 0.03 \mid 0.05 \mid 0.10 \mid 0.50 \mid 0.90$$

### Implementation note

Python 3.11 and R 4.6 produced the reported results, using `gramEvol` as the genetic-algorithm optimiser. Full GE search is compute-intensive: 10 runs × 15 origins × 4 series, plus 30-run projections to 2050. `QUICK=1` reduces only the post-1997 sensitivity run and does not reproduce paper numbers.

### Reported result

One-step total MAPE: ARIMA 2.35%, drift 2.52%, ETS 2.63%, GE 3.10%, naive 5.41%, linear trend 7.84%. Complete ten-year paths average GE 10.69% and ARIMA 10.81%, with no significant pooled difference. GE 2050 total projection is 627.9 TWh, between-run band 279.2–1402.1 TWh.

## Contents

```text
R/
  revision_R1_grammars.R              GE grammars, rolling origins, 2050 runs
  revision_R2_post1997.R              post-1997 structural-break sensitivity
  revision_R2_holdout.R               2021-2025 holdout evaluation
python/
  promote_growth_GE.py                growth-grammar promotion step
  revision_R1_altgrammar_metrics.py   grammar sensitivity metrics, DM tests
  revision_R2_analysis.py             growth persistence, path tests, bootstrap
tests/
  test_metrics.py                     dependency-free metric self-check
outputs/                              generated output location (not versioned)
```

## Data

Input data **not included**; the PLN/ESDM series cannot be redistributed here. Supply your own files.

| File | Columns / sheet |
|---|---|
| `data/history.xlsx` (env `GE_DATA`) | Sheet1: `Tahun`, `Rumah Tangga`, `Industri`, `Usaha dan Umum`, `Total` (GWh) |
| `data/holdout.csv` (env `GE_HOLDOUT`) | `Year`, `Household`, `Industry`, `Commercial-Public`, `Total` (GWh) |
| `data/supplementary.xlsx` (env `GE_SUPPLEMENTARY`) | canonical supplementary workbook read by `revision_R2_analysis.py` |

Years must be unique, ascending and contiguous; at least six observations are needed for the five growth lags; values must be finite, positive and in GWh. Holdout years must follow the historical period.

## Results

### One-year ahead, 2006–2020

MAPE (%); GE is the mean ± SD across ten runs.

| Series | GE | ARIMA | ETS | Drift | Naive | Linear |
|---|---:|---:|---:|---:|---:|---:|
| Household | 3.19 ± 0.33 | 2.81 | 2.77 | 3.17 | 6.44 | 10.50 |
| Industry | 3.95 ± 0.23 | 3.87 | 4.67 | 3.88 | 5.30 | 4.85 |
| Commercial-public | 3.52 ± 0.14 | 2.99 | 2.69 | 3.77 | 6.97 | 13.87 |
| Total | 3.10 ± 0.22 | 2.35 | 2.63 | 2.52 | 5.41 | 7.84 |

GE beat naive and linear trend in every series, but not the stronger benchmarks. Total Diebold–Mariano p-values versus naive, drift, ETS, ARIMA, and linear trend were `0.141`, `0.183`, `0.166`, `0.072`, and `0.002`; only linear trend differed at 5%. Excluding 2020, total MAPE became GE 2.90%, ARIMA 2.16%, drift 2.42%, ETS 2.48%, and naive 5.74%.

### Origin 2010, validated 2011–2020

| Series | GE mean ± SD | ARIMA | Years APE<1% (GE) |
|---|---:|---:|---:|
| Household | 13.88 ± 3.42 | 8.28 | 0.3 |
| Industry | 7.10 ± 5.80 | 10.52 | 0.0 |
| Commercial-public | 19.42 ± 5.12 | 6.13 | 0.0 |
| Total | 5.17 ± 1.15 | 13.16 | 0.7 |

No model kept APE below 1% beyond the first forecast year, so the earlier claim of two-to-five-year sub-1% accuracy was withdrawn.

### Complete ten-year paths, origins 2005–2010

MAPE (%) by series for the two best-level models:

| Series | GE | ARIMA |
|---|---:|---:|
| Household | 12.67 | 16.00 |
| Industry | 6.91 | 7.63 |
| Commercial-public | 15.03 | 6.08 |
| Total | 8.14 | 13.55 |

Averaged over the four series:

| Model | MAPE |
|---|---:|
| GP-r5 | 9.31 |
| GP-r3 | 9.76 |
| GE | 10.69 |
| ARIMA | 10.81 |
| ETS | 12.10 |
| GP-r1 | 13.29 |
| Drift | 14.08 |
| GP-mean | 15.81 |

Pooled GE–ARIMA mean APE differential was −0.13 percentage points: Harvey-corrected DM = −0.12, `p = 0.903`, origin-block bootstrap 95% interval `[−1.62, 1.31]`. GE beat ARIMA for total consumption (`p = 0.044`) while ARIMA beat GE for commercial-public (`p < 0.001`). Pooled GE beat drift (`p = 0.005`) and GP-mean (`p < 0.001`), but not ETS (`p = 0.177`), GP-r3 (`p = 0.131`), or GP-r5 (`p = 0.397`).

### Projection to 2050

TWh; GE ensemble median with between-run band.

| Year | GE ensemble | ARIMA [95% PI] | ETS [95% PI] |
|---|---:|---:|---:|
| 2025 | 296.7 [279.6–326.1] | 281.8 [254.0–309.6] | 283.1 [224.1–342.1] |
| 2030 | 342.7 [293.2–436.5] | 320.1 [264.9–375.3] | 320.4 [191.3–449.6] |
| 2040 | 476.4 [298.9–782.3] | 396.6 [272.8–520.4] | 395.1 [62.9–727.2] |
| 2050 | 627.9 [279.2–1402.1] | 473.0 [264.9–681.2] | 469.7 [−154.5–1093.9] |

The GE band reflects variation across evolved structures, not calibrated prediction uncertainty; the residual-bootstrap 2050 interval spans 63.5–2558.7 TWh. Projection omits GDP, population, prices, electrification, and policy, and is an illustrative baseline scenario.

### Final holdout, 2021–2025

MAPE (%):

| Model | Household | Industry | Comm.-public | Total | Average |
|---|---:|---:|---:|---:|---:|
| GE | 13.28 (2.16) | 5.93 (0.00) | 34.25 (1.35) | 5.15 (1.02) | 14.65 |
| GP-r5 | 2.37 | 6.97 | 9.99 | 3.05 | 5.59 |
| GP-r3 | 7.48 | 13.17 | 11.69 | 4.11 | 9.11 |
| GP-mean | 18.91 | 3.74 | 2.83 | 6.65 | 8.03 |
| GP-r1 | 14.91 | 34.33 | 34.89 | 16.73 | 25.22 |
| ARIMA | 8.58 | 12.18 | 15.34 | 7.04 | 10.79 |
| ETS | 4.22 | 8.77 | 22.29 | 6.46 | 10.43 |
| Drift | 2.06 | 12.18 | 12.76 | 7.60 | 8.65 |
| Naive | 9.03 | 18.64 | 19.51 | 14.80 | 15.50 |
| Linear | 11.40 | 8.19 | 12.80 | 10.86 | 10.81 |

GE parenthetical values are SDs across ten runs. GE is the most accurate standard benchmark for both total and industry consumption, but its four-series average (14.65%) is last among the seven models the manuscript ranks and eighth of the ten listed, ahead of only the naive forecast (15.50%) and persistence r1 (25.22%); the average is driven by the commercial-public failure (34.25%).

### Statistical tests

One-step comparisons use Diebold–Mariano tests with squared-error loss, and the same statistic is reused on path losses:

$$\mathrm{DM}=\frac{\bar d}{\sqrt{\hat\sigma^2_{\mathrm{HAC}}/n}},\qquad d_i=\left(y_i-\hat y^{A}_i\right)^2-\left(y_i-\hat y^{B}_i\right)^2$$

Ten-year comparisons use the Harvey small-sample correction and HAC autocovariances through lag 9. Path losses are per-forecast APE differentials, with a 5,000-resample origin-block bootstrap for the pooled contrast. `python/revision_R1_altgrammar_metrics.py` and `python/revision_R2_analysis.py` reproduce the DM and bootstrap comparisons; the ADF, KPSS, Ljung–Box and Bai–Perron diagnostics quoted in the paper are not reproduced by these scripts. ADF and KPSS guide differencing; Ljung–Box tests ARIMA residuals; Bai–Perron tests growth-rate breaks. Household, industry, and total series show a break after 1997; commercial-public does not.

### Result workbooks

Raw outputs (`rolling_forecasts.csv`, path tests, bootstrap draws, projection bands) are written under `outputs/` and are not versioned. Tables above match the accepted manuscript.

## Requirements

Python 3.11: `numpy`, `pandas`, `scipy`, plus `openpyxl` to read the `.xlsx` workbook. R 4.6: `gramEvol`, `forecast`, `readxl`, `parallel`.

```bash
python -m pip install -r requirements.txt
Rscript -e 'install.packages(c("gramEvol", "forecast", "readxl", "parallel"))'

Rscript R/revision_R1_grammars.R data/history.xlsx outputs
python python/promote_growth_GE.py --data data/history.xlsx --outputs outputs
python python/revision_R1_altgrammar_metrics.py --data data/history.xlsx --outputs outputs
Rscript R/revision_R2_post1997.R data/history.xlsx outputs
Rscript R/revision_R2_holdout.R data/history.xlsx outputs data/holdout.csv
python python/revision_R2_analysis.py --supplementary data/supplementary.xlsx --outputs outputs
python tests/test_metrics.py
```

## Citation

```bibtex
@article{Raharjo_GE_IJTech,
  title   = {Grammatical Evolution for Short- and Long-Term Electricity Consumption Forecasting in Indonesia},
  author  = {Raharjo, Jangkung and Suyanto and Wijayanto, Inung and Ikhsan, Rifki Rahman Nur and Hasudungan, Jaspar and Ramadhan, Ardiansyah},
  journal = {International Journal of Technology (IJTech)},
  year    = {2026},
  note    = {Accepted; volume, issue, pages, and DOI not yet assigned}
}
```

## License

[![CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](LICENSE)

Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). **Attribution is required**: any use of this code, results, or figures, including in publications, must cite:

> Jangkung Raharjo; Suyanto; Inung Wijayanto; Rifki Rahman Nur Ikhsan; Jaspar Hasudungan; Ardiansyah Ramadhan (2026). Grammatical Evolution for Short- and Long-Term Electricity Consumption Forecasting in Indonesia. *International Journal of Technology (IJTech)*, accepted. DOI not yet assigned.
