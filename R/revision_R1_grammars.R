# Revision R1 (EECE-8694), part 2: alternative grammar structures + bootstrap uncertainty for 2050.
# Pre-specified variants (fixed before looking at the results), same rolling-origin protocol, settings and seeds as revision_R1.R:
#   G1 "Lag"      : original grammar (x1..x5, d1..d5, constants) -> results already in rolling_forecasts.csv
#   G2 "Growth"   : GE evolves the growth rate g from lagged growth rates r1..r5; forecast = x1 * (1 + g)
#   G3 "Lag+Mean" : G1 plus dbar = mean annual increment over the training window (a drift-type term)
# Run: Rscript R/revision_R1_grammars.R data/history.xlsx outputs
suppressPackageStartupMessages({ library(gramEvol); library(readxl); library(parallel); library(forecast) })
args <- commandArgs(trailingOnly = TRUE)
data_file <- if (length(args) >= 1) args[1] else Sys.getenv("GE_DATA", "data/history.xlsx")
out <- if (length(args) >= 2) args[2] else Sys.getenv("GE_OUTPUT_DIR", "outputs")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
raw <- read_excel(data_file, sheet = "Sheet1")
years <- raw$Tahun
S <- list(Household = raw$`Rumah Tangga`, Industry = raw$Industri,
          `Commercial-Public` = raw$`Usaha dan Umum`, Total = raw$Total)
P <- list(pop = 200, gens = 150, elit = 2, depth = 5, wraps = 3, runs = 10, lambda = 0.05, seed0 = 1000)
LAGS <- 6
cplx <- function(e) length(all.names(e))
mape <- function(a, f) 100 * mean(abs((a - f) / a))

GR <- list(
  Lag = CreateGrammar(list(
    expr  = grule(op(expr, expr), pre(expr), var, var, const),
    op    = grule(`+`, `-`, `*`, `/`),
    pre   = grule(sin, cos, tan, exp),
    var   = grule(x1, x2, x3, x4, x5, d1, d2, d3, d4, d5),
    const = grule(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9))),
  Growth = CreateGrammar(list(
    expr  = grule(op(expr, expr), pre(expr), var, var, const),
    op    = grule(`+`, `-`, `*`, `/`),
    pre   = grule(sin, cos, tan, exp),
    var   = grule(r1, r2, r3, r4, r5),
    const = grule(0.01, 0.02, 0.03, 0.05, 0.1, 0.5, 0.9))),
  LagMean = CreateGrammar(list(
    expr  = grule(op(expr, expr), pre(expr), var, var, const),
    op    = grule(`+`, `-`, `*`, `/`),
    pre   = grule(sin, cos, tan, exp),
    var   = grule(x1, x2, x3, x4, x5, d1, d2, d3, d4, d5, dbar),
    const = grule(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9))))

# features at target positions idx; dbar is computed from the training window only (passed in)
feats <- function(y, idx, dbar) {
  L <- function(k) y[idx - k]
  list(x1 = L(1), x2 = L(2), x3 = L(3), x4 = L(4), x5 = L(5),
       d1 = L(1) - L(2), d2 = L(2) - L(3), d3 = L(3) - L(4), d4 = L(4) - L(5), d5 = L(5) - L(6),
       r1 = L(1) / L(2) - 1, r2 = L(2) / L(3) - 1, r3 = L(3) / L(4) - 1, r4 = L(4) / L(5) - 1, r5 = L(5) / L(6) - 1,
       dbar = rep(dbar, length(idx)))
}
pred <- function(g, e, X) {
  f <- suppressWarnings(eval(e, X)); if (length(f) == 1) f <- rep(f, length(X$x1))
  if (g == "Growth") X$x1 * (1 + f) else f
}
fitGE <- function(g, ytr, seed) {
  idx <- (LAGS + 1):length(ytr); dbar <- mean(diff(ytr)); X <- feats(ytr, idx, dbar); a <- ytr[idx]
  cost <- function(e) { f <- pred(g, e, X); if (any(!is.finite(f))) return(1e10); mape(a, f) + P$lambda * cplx(e) }
  set.seed(seed)
  r <- GrammaticalEvolution(GR[[g]], cost, optimizer = "ga", popSize = P$pop, iterations = P$gens,
                            elitism = P$elit, max.depth = P$depth, wrappings = P$wraps)
  e <- r$best$expressions
  list(e = e, res = (a - pred(g, e, X)) / pred(g, e, X), dbar = dbar)   # relative in-sample residuals
}
fcGE <- function(g, fit, ytr, h, shocks = NULL) {
  y <- ytr
  for (k in 1:h) {
    f <- pred(g, fit$e, feats(y, length(y) + 1, fit$dbar))
    if (!is.null(shocks)) f <- f * (1 + shocks[k])
    y <- c(y, if (is.finite(f)) f else NA_real_)
  }
  tail(y, h)
}

origins <- 2005:2019; H <- 10
jobs <- expand.grid(g = c("Growth", "LagMean"), series = names(S), T = origins, run = 1:P$runs, stringsAsFactors = FALSE)
cl <- makeCluster(max(1, detectCores() - 1))
clusterExport(cl, c("S", "years", "P", "LAGS", "cplx", "mape", "GR", "feats", "pred", "fitGE", "fcGE", "H", "jobs"))
invisible(clusterEvalQ(cl, suppressPackageStartupMessages(library(gramEvol))))
t0 <- Sys.time()
rows <- parLapplyLB(cl, seq_len(nrow(jobs)), function(j) {
  g <- jobs$g[j]; s <- jobs$series[j]; T <- jobs$T[j]; r <- jobs$run[j]
  y <- S[[s]]; ntr <- which(years == T); h <- min(H, length(y) - ntr); ytr <- y[1:ntr]
  seed <- P$seed0 + r * 1000 + which(names(S) == s) * 100 + (T - 2000)       # same seeds as G1
  fit <- fitGE(g, ytr, seed); fc <- fcGE(g, fit, ytr, h)
  data.frame(grammar = g, series = s, origin = T, run = r, seed = seed, h = 1:h, year = T + 1:h,
             actual = y[ntr + 1:h], forecast = fc, expr = paste(deparse(fit$e[[1]]), collapse = ""), complexity = cplx(fit$e))
})
alt <- do.call(rbind, rows)
alt$ape <- 100 * abs(alt$actual - alt$forecast) / alt$actual
write.csv(alt, file.path(out, "rolling_forecasts_altgrammars.csv"), row.names = FALSE)
cat("alt grammars done in", format(Sys.time() - t0), "\n")

## ---- 2050: 30 runs per grammar; bootstrap band = each run iterated with resampled in-sample relative residuals ----
B <- 50
clusterExport(cl, "B")
lt <- parLapplyLB(cl, 1:(3 * P$runs * 3), function(k) {
  g <- c("Lag", "Growth", "LagMean")[(k - 1) %/% 30 + 1]; r <- (k - 1) %% 30 + 1
  y <- S$Total; seed <- P$seed0 + 99000 + r
  fit <- fitGE(g, y, seed)
  base <- fcGE(g, fit, y, 30)
  set.seed(seed + 7)
  boot <- sapply(1:B, function(b) fcGE(g, fit, y, 30, shocks = sample(fit$res - mean(fit$res), 30, replace = TRUE)))
  data.frame(grammar = g, run = r, year = 2021:2050, forecast = base,
             blo = apply(boot, 1, quantile, 0.025, na.rm = TRUE), bhi = apply(boot, 1, quantile, 0.975, na.rm = TRUE),
             expr = paste(deparse(fit$e[[1]]), collapse = ""))
})
stopCluster(cl)
lt <- do.call(rbind, lt)
write.csv(lt, file.path(out, "longterm_GE_altgrammars_bootstrap.csv"), row.names = FALSE)
cat("All done in", format(Sys.time() - t0), "\n")
