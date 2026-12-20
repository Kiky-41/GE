# Revision R2 (EECE-8694): Growth-GE trained on the post-break window 1998..T (vs full history 1989..T).
# Same grammar, settings, seeds and rolling-origin protocol as revision_R1_grammars.R.
# Run: Rscript R/revision_R2_post1997.R data/history.xlsx outputs
suppressPackageStartupMessages({ library(gramEvol); library(readxl); library(parallel) })
args <- commandArgs(trailingOnly = TRUE)
data_file <- if (length(args) >= 1) args[1] else Sys.getenv("GE_DATA", "data/history.xlsx")
out <- if (length(args) >= 2) args[2] else Sys.getenv("GE_OUTPUT_DIR", "outputs")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
raw <- read_excel(data_file, sheet = "Sheet1")
years <- raw$Tahun
S <- list(Household = raw$`Rumah Tangga`, Industry = raw$Industri,
          `Commercial-Public` = raw$`Usaha dan Umum`, Total = raw$Total)
P <- list(pop = 200, gens = 150, elit = 2, depth = 5, wraps = 3, runs = 10, lambda = 0.05, seed0 = 1000)
if (nzchar(Sys.getenv("QUICK"))) { P$pop <- 30; P$gens <- 10; P$runs <- 2 }
LAGS <- 6; START <- 1998
cplx <- function(e) length(all.names(e))
mape <- function(a, f) 100 * mean(abs((a - f) / a))
G <- CreateGrammar(list(
  expr  = grule(op(expr, expr), pre(expr), var, var, const),
  op    = grule(`+`, `-`, `*`, `/`),
  pre   = grule(sin, cos, tan, exp),
  var   = grule(r1, r2, r3, r4, r5),
  const = grule(0.01, 0.02, 0.03, 0.05, 0.1, 0.5, 0.9)))
feats <- function(y, idx) {
  L <- function(k) y[idx - k]
  list(x1 = L(1), r1 = L(1) / L(2) - 1, r2 = L(2) / L(3) - 1, r3 = L(3) / L(4) - 1,
       r4 = L(4) / L(5) - 1, r5 = L(5) / L(6) - 1)
}
pred <- function(e, X) { f <- suppressWarnings(eval(e, X)); if (length(f) == 1) f <- rep(f, length(X$x1)); X$x1 * (1 + f) }
# Lags for the first fitted targets may reach back before 1998 (inputs only); fitted TARGETS are >= START.
fitGE <- function(y, ntr, seed) {
  idx <- which(years >= START & years <= years[ntr]); idx <- idx[idx > LAGS]
  X <- feats(y, idx); a <- y[idx]
  cost <- function(e) { f <- pred(e, X); if (any(!is.finite(f))) return(1e10); mape(a, f) + P$lambda * cplx(e) }
  set.seed(seed)
  GrammaticalEvolution(G, cost, optimizer = "ga", popSize = P$pop, iterations = P$gens,
                       elitism = P$elit, max.depth = P$depth, wrappings = P$wraps)$best$expressions
}
fcGE <- function(e, ytr, h) { y <- ytr
  for (k in 1:h) { f <- pred(e, feats(y, length(y) + 1)); y <- c(y, if (is.finite(f)) f else NA_real_) }
  tail(y, h) }

origins <- 2005:2019; H <- 10
jobs <- expand.grid(series = names(S), T = origins, run = 1:P$runs, stringsAsFactors = FALSE)
cl <- makeCluster(max(1, detectCores() - 1))
clusterExport(cl, c("S", "years", "P", "LAGS", "START", "cplx", "mape", "G", "feats", "pred", "fitGE", "fcGE", "H", "jobs"))
invisible(clusterEvalQ(cl, suppressPackageStartupMessages(library(gramEvol))))
t0 <- Sys.time()
rows <- parLapplyLB(cl, seq_len(nrow(jobs)), function(j) {
  s <- jobs$series[j]; T <- jobs$T[j]; r <- jobs$run[j]
  y <- S[[s]]; ntr <- which(years == T); h <- min(H, length(y) - ntr)
  seed <- P$seed0 + r * 1000 + which(names(S) == s) * 100 + (T - 2000)
  e <- fitGE(y, ntr, seed); fc <- fcGE(e, y[1:ntr], h)
  data.frame(train = "1998-T", series = s, origin = T, run = r, seed = seed, h = 1:h, year = T + 1:h,
             actual = y[ntr + 1:h], forecast = fc, expr = paste(deparse(e[[1]]), collapse = ""), complexity = cplx(e))
})
stopCluster(cl)
d <- do.call(rbind, rows); d$ape <- 100 * abs(d$actual - d$forecast) / d$actual
write.csv(d, file.path(out, "rolling_forecasts_post1997.csv"), row.names = FALSE)
cat("done in", format(Sys.time() - t0), "\n")
