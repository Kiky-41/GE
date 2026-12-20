# Revision R2 (EECE-8694): final holdout. All models trained on 1989-2020 only, forecasting 2021..last year in holdout_2021_2025.csv.
# Holdout data never enter fitting or expression selection. Run: Rscript revision_R2_holdout.R (from [Program]).
suppressPackageStartupMessages({ library(gramEvol); library(readxl); library(parallel); library(forecast) })
args <- commandArgs(trailingOnly = TRUE)
data_file <- if (length(args) >= 1) args[1] else Sys.getenv("GE_DATA", "data/history.xlsx")
out <- if (length(args) >= 2) args[2] else Sys.getenv("GE_OUTPUT_DIR", "outputs")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
raw <- read_excel(data_file, sheet = "Sheet1")
holdout_file <- if (length(args) >= 3) args[3] else Sys.getenv("GE_HOLDOUT", "data/holdout.csv")
ho <- read.csv(holdout_file, check.names = FALSE)
SN <- c("Household", "Industry", "Commercial-Public", "Total")
stopifnot(tail(raw$Tahun, 1) == 2020, identical(ho$Year, 2021:2025), all(SN %in% names(ho)), !anyNA(ho[c("Year", SN)]))
S <- list(Household = raw$`Rumah Tangga`, Industry = raw$Industri, `Commercial-Public` = raw$`Usaha dan Umum`, Total = raw$Total)
H <- nrow(ho)
P <- list(pop = 200, gens = 150, elit = 2, depth = 5, wraps = 3, runs = 10, lambda = 0.05, seed0 = 1000)
LAGS <- 6
cplx <- function(e) length(all.names(e))
mape <- function(a, f) 100 * mean(abs((a - f) / a))
G <- CreateGrammar(list(
  expr  = grule(op(expr, expr), pre(expr), var, var, const),
  op    = grule(`+`, `-`, `*`, `/`),
  pre   = grule(sin, cos, tan, exp),
  var   = grule(r1, r2, r3, r4, r5),
  const = grule(0.01, 0.02, 0.03, 0.05, 0.1, 0.5, 0.9)))
feats <- function(y, idx) { L <- function(k) y[idx - k]
  list(x1 = L(1), r1 = L(1) / L(2) - 1, r2 = L(2) / L(3) - 1, r3 = L(3) / L(4) - 1, r4 = L(4) / L(5) - 1, r5 = L(5) / L(6) - 1) }
pred <- function(e, X) { f <- suppressWarnings(eval(e, X)); if (length(f) == 1) f <- rep(f, length(X$x1)); X$x1 * (1 + f) }
fitGE <- function(y, seed) {
  idx <- (LAGS + 1):length(y); X <- feats(y, idx); a <- y[idx]
  cost <- function(e) { f <- pred(e, X); if (any(!is.finite(f))) return(1e10); mape(a, f) + P$lambda * cplx(e) }
  set.seed(seed)
  GrammaticalEvolution(G, cost, optimizer = "ga", popSize = P$pop, iterations = P$gens,
                       elitism = P$elit, max.depth = P$depth, wrappings = P$wraps)$best$expressions }
fcGE <- function(e, y, h) { for (k in 1:h) { f <- pred(e, feats(y, length(y) + 1)); y <- c(y, if (is.finite(f)) f else NA) }; tail(y, h) }

jobs <- expand.grid(series = SN, run = 1:P$runs, stringsAsFactors = FALSE)
ge <- do.call(rbind, mclapply(seq_len(nrow(jobs)), function(j) {
  s <- jobs$series[j]; r <- jobs$run[j]; seed <- P$seed0 + r * 1000 + which(SN == s) * 100 + 20   # same seed rule, T = 2020
  e <- fitGE(S[[s]], seed)
  data.frame(series = s, model = "GE", run = r, year = ho$Year, h = 1:H, forecast = fcGE(e, S[[s]], H),
             expr = paste(deparse(e[[1]]), collapse = ""))
}, mc.cores = if (.Platform$OS.type == "windows") 1 else max(1, detectCores() - 1)))
bl <- do.call(rbind, lapply(SN, function(s) {
  y <- S[[s]]; t <- ts(y); n <- length(y)
  cagr <- (y[n] / y[1])^(1 / (n - 1)) - 1
  gp <- function(k) { z <- y; for (i in 1:H) z <- c(z, tail(z, 1) * (1 + z[length(z) - k + 1] / z[length(z) - k] - 1)); tail(z, H) }
  fc <- list(Naive = rep(y[n], H), Drift = y[n] + (y[n] - y[1]) / (n - 1) * (1:H),
             ETS = as.numeric(forecast(ets(t), h = H)$mean), ARIMA = as.numeric(forecast(auto.arima(t), h = H)$mean),
             LinearTrend = as.numeric(forecast(tslm(t ~ trend), h = H)$mean),
             `GP-r1` = gp(1), `GP-r3` = gp(3), `GP-r5` = gp(5), `GP-mean` = y[n] * (1 + cagr)^(1:H))
  do.call(rbind, lapply(names(fc), function(m) data.frame(series = s, model = m, run = NA, year = ho$Year, h = 1:H, forecast = fc[[m]], expr = NA)))
}))
d <- rbind(ge, bl)
d$actual <- mapply(function(s, yr) ho[ho$Year == yr, s], d$series, d$year)
d$ape <- 100 * abs(d$actual - d$forecast) / d$actual
write.csv(d, file.path(out, "holdout_forecasts.csv"), row.names = FALSE)
cat("holdout done\n")
