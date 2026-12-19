###############################################################################
#  Applied Project - Macro M2 EGR
#  Revisiting Blanchard & Quah (1989) with updated US data
#
#  Bivariate VAR: [ real per capita GDP growth , unemployment rate ]
#  Identification: long-run restriction (demand shocks have no long-run
#  effect on the LEVEL of output).
#
#  Outputs (folder "results/"):
#    - IRFs of log output LEVEL (cumulated growth responses) and of the
#      unemployment rate to supply and demand shocks, with bootstrap bands
#    - Forecast error variance decompositions (FEVD)
#    - Historical decomposition + recession episodes table
#    - Lag selection criteria and residual diagnostics
#    - Sub-sample and robustness comparisons
#
#  Base R only: no package needed. Data are downloaded from FRED the first
#  time and cached in "data/".
###############################################################################

rm(list = ls())

## ---------------------------------------------------------------------------
## Project folder = folder containing this script. The "data" and "results"
## folders are created there, whatever R's current working directory is.
## Works with Rscript, with source() / the RStudio "Source" button, and when
## the code is run line by line in RStudio (Ctrl+Enter).
## ---------------------------------------------------------------------------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)               # 1) Rscript file.R
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) == 1) return(dirname(normalizePath(f)))
  for (i in rev(seq_len(sys.nframe()))) {                 # 2) source("file.R")
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) &&   # 3) RStudio, Ctrl+Enter
      rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(dirname(normalizePath(p)))
  }
  warning("Script location not found: using the current working directory. ",
          "In RStudio: Session > Set Working Directory > To Source File Location.")
  getwd()
}
project_dir <- get_script_dir()

## ===========================================================================
## 0. SETTINGS
## ===========================================================================
cfg <- list(
  data_dir    = file.path(project_dir, "data"),
  pop         = "cnp16_adj",  # "cnp16_adj" (CNP16OV, January jumps removed - baseline),
  # "cnp16_raw" (CNP16OV as published) or "bea" (BEA population)
  out_dir     = file.path(project_dir, "results"),
  end_q       = 2025.75,      # last quarter used: 2025Q4 (year + (q-1)/4)
  pmax        = 12,           # max lag for the information criteria
  lag_rule    = "AIC",        # "AIC", "BIC", "HQ" or an integer (e.g. 8 as in BQ)
  H           = 40,           # IRF horizon (quarters)
  nboot       = 1000,         # bootstrap replications
  boot        = "iid",        # "iid" (resampling of residuals, baseline), "mbb"
  # (residual-based moving block bootstrap) or "wild"
  block       = NULL,         # MBB block length; NULL = round(n^(1/3))
  bands       = c(0.68, 0.90),# confidence levels for the bands
  seed        = 12345,
  covid       = "dummies",    # "dummies" (impulse dummies 2020Q1 to 2021Q1),
  # "exclude" (stop in 2019Q4) or "none"
  detrend_dy  = "none",       # "none" or "break1974" (BQ: mean break in 1974Q1)
  detrend_u   = "none",       # "none" or "linear"    (BQ: linear trend)
  fevd_h      = c(1, 4, 8, 12, 20, 40)   # horizons reported in the tables
)

dir.create(cfg$data_dir, showWarnings = FALSE)
dir.create(cfg$out_dir,  showWarnings = FALSE)
cat("Project folder:", project_dir, "\n")

## ===========================================================================
## 1. DATA
## ===========================================================================
## GDPC1           : Real GDP, billions of chained 2017 $, quarterly, SAAR
## CNP16OV         : Civilian noninstitutional population 16+, monthly (thousands)
## UNRATE          : Civilian unemployment rate, monthly, SA (%)
## B230RC0Q173SBEA : Population (midperiod, thousands), BEA, quarterly
##                   -> only used as a robustness check

## Download dates are kept in data/vintage.csv, next to the series, because a
## file's modification date changes when the repository is cloned or copied.
vintage_file <- function(dir = cfg$data_dir) file.path(dir, "vintage.csv")
record_vintage <- function(id, date, dir = cfg$data_dir) {
  f <- vintage_file(dir)
  v <- if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else
    data.frame(series = character(0), downloaded = character(0))
  v <- rbind(v[v$series != id, ], data.frame(series = id, downloaded = format(date)))
  write.csv(v, f, row.names = FALSE)
}

read_fred <- function(id, dir = cfg$data_dir) {
  f <- file.path(dir, paste0(id, ".csv"))
  if (!file.exists(f)) {
    url <- paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?id=", id)
    message("Downloading ", id, " from FRED ...")
    ok <- tryCatch({ download.file(url, f, quiet = TRUE, mode = "wb"); TRUE },
                   error = function(e) FALSE, warning = function(w) FALSE)
    if (!ok) { if (file.exists(f)) file.remove(f)
      message("  -> could not download ", id); return(NULL) }
    record_vintage(id, Sys.Date(), dir)
  }
  d <- read.csv(f, stringsAsFactors = FALSE, na.strings = c(".", ""))
  names(d)[1:2] <- c("date", "value")
  d <- d[, c("date", "value")]
  d$date  <- as.Date(d$date)
  d$value <- as.numeric(d$value)
  d[!is.na(d$value), ]
}

qlab <- function(tq) paste0(floor(tq + 1e-8), "Q", round((tq - floor(tq + 1e-8)) * 4) + 1)

## Monthly -> quarterly average.
## A quarter is kept if at least 2 of its 3 months are available. This matters
## for 2025Q4: the October 2025 household survey (CPS) was not collected because
## of the federal shutdown, so UNRATE and CNP16OV have no October 2025 value.
## Incomplete quarters are reported so they can be mentioned in the report.
to_quarterly <- function(d, name = "") {
  yr <- as.integer(format(d$date, "%Y"))
  q  <- (as.integer(format(d$date, "%m")) - 1) %/% 3 + 1
  key <- yr + (q - 1) / 4
  val <- tapply(d$value, key, mean)
  n   <- tapply(d$value, key, length)
  per_q <- max(n)                               # 3 for monthly, 1 for quarterly
  keep  <- n >= min(2, per_q)
  inc   <- as.numeric(names(n)[keep & n < per_q])
  if (length(inc) > 0 && nzchar(name))
    message(name, ": quarter(s) averaged over 2 months only: ", paste(qlab(inc), collapse = ", "))
  data.frame(tq = as.numeric(names(val)[keep]), value = as.numeric(val[keep]))
}

## Neutralise the January population-control adjustments in CNP16OV.
## Every January the BLS introduces new population controls in the CPS without
## revising past data, which creates a level jump between December and January
## (e.g. about +1% in January 2025). Untreated, the jump shows up as a fall in
## per capita GDP growth in Q1 and is read by the VAR as a negative supply shock.
## Fix: the January log change is replaced by the median monthly log change of
## the 12 surrounding months; the excess (the "jump") is removed from all later
## months. Growth rates are then free of breaks; per capita levels are only
## shifted by constants, which does not affect the VAR (it uses growth rates).
adjust_population <- function(d) {
  grid <- seq(min(d$date), max(d$date), by = "month")
  lp   <- approx(d$date, log(d$value), xout = grid)$y     # fills Oct 2025 (log-linear)
  g    <- c(NA, diff(lp))
  mon  <- as.integer(format(grid, "%m"))
  jump <- numeric(length(grid))
  for (i in which(mon == 1 & seq_along(grid) > 7)) {
    win <- setdiff(max(2, i - 6):min(length(grid), i + 6), i)
    jump[i] <- g[i] - median(g[win], na.rm = TRUE)
  }
  adj <- data.frame(year = as.integer(format(grid[jump != 0], "%Y")),
                    jump_pct = round(100 * jump[jump != 0], 3))
  keep <- grid %in% d$date                                  # back to observed months
  list(data = data.frame(date = grid[keep], value = exp(lp - cumsum(jump))[keep]),
       adjustments = adj)
}

## Build the quarterly data set for a given population measure:
##   "cnp16_adj" : CNP16OV with January adjustments neutralised (baseline)
##   "cnp16_raw" : CNP16OV as published
##   "bea"       : BEA total population (robustness)
build_data <- function(pop_type = cfg$pop, verbose = TRUE) {
  gdp <- to_quarterly(read_fred("GDPC1"), "GDPC1")
  une <- to_quarterly(read_fred("UNRATE"), if (verbose) "UNRATE" else "")
  if (pop_type == "bea") {
    pm <- read_fred("B230RC0Q173SBEA")
    if (is.null(pm)) return(NULL)
    pop <- to_quarterly(pm)
  } else {
    pm <- read_fred("CNP16OV")
    if (pop_type == "cnp16_adj") {
      pa <- adjust_population(pm); pm <- pa$data
      if (verbose) {
        big <- pa$adjustments[abs(pa$adjustments$jump_pct) > 0.15, ]
        cat("\nJanuary population-control jumps removed from CNP16OV (|jump| > 0.15%):\n")
        print(big, row.names = FALSE)
        write.csv(pa$adjustments, file.path(cfg$out_dir, "population_adjustments.csv"),
                  row.names = FALSE)
      }
    }
    pop <- to_quarterly(pm, if (verbose) "CNP16OV" else "")
  }
  raw <- Reduce(function(a, b) merge(a, b, by = "tq"),
                list(setNames(gdp, c("tq", "gdp")),
                     setNames(pop, c("tq", "pop")),
                     setNames(une, c("tq", "u"))))
  raw <- raw[raw$tq <= cfg$end_q + 1e-8, ]
  ## Output growth: 100 * first difference of log real GDP per capita
  lypc <- log(raw$gdp / raw$pop)
  data.frame(tq = raw$tq[-1], dy = 100 * diff(lypc), u = raw$u[-1])
}

dat <- build_data(cfg$pop)
cat("\nData:", qlab(min(dat$tq)), "-", qlab(max(dat$tq)), "(", nrow(dat), "quarters ),",
    "population measure:", cfg$pop, "\n")
write.csv(transform(dat, quarter = qlab(tq)), file.path(cfg$out_dir, "data_used.csv"),
          row.names = FALSE)

## Augmented Dickey-Fuller test on the unemployment rate (constant, 4 lags):
## t-statistic of rho in  du_t = a + rho * u_{t-1} + sum_i g_i du_{t-i} + e_t.
## 5% critical value with a constant: about -2.87 (1%: -3.44, 10%: -2.57).
adf_t <- function(u, k = 4) {
  du <- diff(u); n <- length(du)
  y  <- du[(k + 1):n]
  X  <- cbind(1, u[(k + 1):n], sapply(1:k, function(i) du[(k + 1 - i):(n - i)]))
  f  <- lm.fit(X, y)
  s2 <- sum(f$residuals^2) / (length(y) - ncol(X))
  unname(f$coefficients[2] / sqrt(s2 * solve(crossprod(X))[2, 2]))
}
adf <- data.frame(sample = c("Full sample", "Ending in 2019Q4"),
                  t_stat = round(c(adf_t(dat$u), adf_t(dat$u[dat$tq < 2020])), 2))
write.csv(adf, file.path(cfg$out_dir, "adf_unemployment.csv"), row.names = FALSE)
cat("ADF test on unemployment (constant, 4 lags):\n"); print(adf, row.names = FALSE)


## NBER recessions (peak, trough) - used for shading and the episode table
nber <- data.frame(
  peak   = c(1948.75, 1953.25, 1957.50, 1960.25, 1969.75, 1973.75, 1980.00,
             1981.50, 1990.50, 2001.00, 2007.75, 2019.75),
  trough = c(1949.75, 1954.25, 1958.25, 1961.00, 1970.75, 1975.00, 1980.50,
             1982.75, 1991.00, 2001.75, 2009.25, 2020.25))

## Figure 1 of the report: the two series (2020Q2-Q3 output growth truncated)
png(file.path(cfg$out_dir, "data_series.png"), width = 2000, height = 1300, res = 200)
par(mfrow = c(2, 1), mar = c(3, 4, 3, 1))
shade <- function(yl) for (r in seq_len(nrow(nber)))
  rect(nber$peak[r], yl[1], nber$trough[r], yl[2], col = "grey88", border = NA)
yl <- c(-3.5, 4)
plot(dat$tq, dat$dy, type = "n", ylim = yl, xlab = "", ylab = "%",
     main = "Real GDP per capita growth (quarterly, log difference x 100)")
shade(yl); abline(h = 0, lty = 3)
lines(dat$tq, pmax(pmin(dat$dy, yl[2]), yl[1]), col = "#1f4e9c", lwd = 1.3)
for (q in c(2020.25, 2020.5)) {
  v <- dat$dy[abs(dat$tq - q) < 1e-8]
  if (length(v)) text(q, if (v < 0) yl[1] + 0.3 else yl[2] - 0.3,
                      sprintf("%s: %+.1f", qlab(q), v), cex = 0.7, pos = 2)
}
yl <- range(dat$u)
plot(dat$tq, dat$u, type = "n", ylim = yl, xlab = "", ylab = "%",
     main = "Civilian unemployment rate (quarterly average)")
shade(yl); lines(dat$tq, dat$u, col = "#c0392b", lwd = 1.5)
invisible(dev.off())

## ===========================================================================
## 2. VAR TOOLS
## ===========================================================================

## Pre-treatment of the series on a given sample (BQ-style options)
prepare <- function(d, detrend_dy = cfg$detrend_dy, detrend_u = cfg$detrend_u) {
  if (detrend_dy == "break1974") {
    brk <- as.numeric(d$tq >= 1974)
    if (length(unique(brk)) > 1) d$dy <- resid(lm(d$dy ~ brk)) + mean(d$dy)
  }
  if (detrend_u == "linear") {
    tt <- seq_len(nrow(d))
    d$u <- resid(lm(d$u ~ tt)) + mean(d$u)
  }
  d
}

## Covid impulse dummies (only columns that are non-zero in the sample)
## One impulse dummy per quarter from 2020Q1 (lockdowns start in March) to
## 2021Q1 (reopening, stimulus checks). With dummies on 2020Q2-Q3 only, the
## rebound of 2020Q4-2021Q1 stays in the residuals and shows up as spurious
## first-order residual autocorrelation.
covid_dummies <- function(tq) {
  qs <- c(2020.00, 2020.25, 2020.50, 2020.75, 2021.00)
  D  <- sapply(qs, function(q) as.numeric(abs(tq - q) < 1e-8))
  D  <- matrix(D, nrow = length(tq)); colnames(D) <- paste0("d", qlab(qs))
  D[, colSums(D) > 0, drop = FALSE]
}

## OLS estimation of a VAR(p) with constant and optional exogenous dummies
## Y_t = c + D_t g + A_1 Y_{t-1} + ... + A_p Y_{t-p} + u_t
est_var <- function(Y, p, exog = NULL) {
  Y <- as.matrix(Y); T <- nrow(Y); K <- ncol(Y)
  Yt <- Y[(p + 1):T, , drop = FALSE]
  X  <- matrix(1, T - p, 1)
  if (!is.null(exog) && ncol(exog) > 0) {
    ex <- exog[(p + 1):T, , drop = FALSE]
    ex <- ex[, colSums(abs(ex)) > 0, drop = FALSE]   # drop dummies outside sample
    exog_used <- exog[, colnames(ex), drop = FALSE]
    X <- cbind(X, ex)
  } else exog_used <- NULL
  nd <- ncol(X)                                      # deterministic regressors
  for (j in 1:p) X <- cbind(X, Y[(p + 1 - j):(T - j), , drop = FALSE])
  B <- solve(crossprod(X), crossprod(X, Yt))
  U <- Yt - X %*% B
  A <- lapply(1:p, function(j) t(B[nd + (j - 1) * K + 1:K, , drop = FALSE]))
  Sigma <- crossprod(U) / (nrow(Yt) - ncol(X))       # dof-corrected
  list(B = B, A = A, U = U, Sigma = Sigma, p = p, K = K, nd = nd,
       Y = Y, exog = exog_used, n = nrow(Yt))
}

## Largest modulus of the companion-matrix eigenvalues (stability check)
max_root <- function(A) {
  K <- nrow(A[[1]]); p <- length(A)
  C <- matrix(0, K * p, K * p)
  C[1:K, ] <- do.call(cbind, A)
  if (p > 1) C[(K + 1):(K * p), 1:(K * (p - 1))] <- diag(K * (p - 1))
  max(Mod(eigen(C, only.values = TRUE)$values))
}

## Reduced-form MA coefficients: Psi_0 = I, Psi_h = sum_j A_j Psi_{h-j}
ma_coefs <- function(A, H) {
  K <- nrow(A[[1]]); p <- length(A)
  Psi <- vector("list", H + 1); Psi[[1]] <- diag(K)
  for (h in 1:H) {
    acc <- matrix(0, K, K)
    for (j in 1:min(h, p)) acc <- acc + A[[j]] %*% Psi[[h - j + 1]]
    Psi[[h + 1]] <- acc
  }
  Psi
}

## Blanchard-Quah identification
##   A(1) = I - sum A_j ; C(1) = A(1)^{-1} (long-run multiplier)
##   Long-run covariance  C(1) Sigma C(1)' = P P'  (P lower triangular)
##   Impact matrix        B0 = A(1) P   (so that B0 B0' = Sigma)
##   => long-run effect of shock 2 (demand) on cumulated dy is P[1,2] = 0
## Shock 1 = supply (permanent), shock 2 = demand (transitory)
bq_identify <- function(A, Sigma) {
  K  <- nrow(Sigma)
  A1 <- diag(K) - Reduce(`+`, A)
  C1 <- solve(A1)
  P  <- t(chol(C1 %*% Sigma %*% t(C1)))
  B0 <- A1 %*% P
  # Sign normalisation: supply raises output in the long run (P[1,1] > 0 by
  # Cholesky); a positive demand shock LOWERS unemployment on impact.
  # (Normalising on the output impact fails when that impact is close to zero,
  #  as in the 2000-2025 sub-sample.)
  if (B0[2, 2] > 0) B0[, 2] <- -B0[, 2]
  list(B0 = B0, LR = C1 %*% B0)
}

## Structural IRFs, 1 s.d. shocks.
## out[h+1, , ] : rows = shocks (supply, demand)
##   y : response of the LOG LEVEL of output (cumulated dy responses), in %
##   dy: response of output growth
##   u : response of the unemployment rate, in pp
struct_irf <- function(A, B0, H) {
  Psi <- ma_coefs(A, H)
  Th  <- array(NA, c(H + 1, 2, 2))              # [h, variable, shock]
  for (h in 0:H) Th[h + 1, , ] <- Psi[[h + 1]] %*% B0
  list(dy = Th[, 1, ], y = apply(Th[, 1, ], 2, cumsum), u = Th[, 2, ])
}

## FEVD of the LEVEL of output and of unemployment.
## Share of shock j in the h-step ahead forecast error variance
## = sum_{i<h} R_i(j)^2 / sum_k sum_{i<h} R_i(k)^2
fevd <- function(irf) {
  f <- function(R) { cs <- apply(R^2, 2, cumsum); cs / rowSums(cs) }
  list(y = f(irf$y), u = f(irf$u))  # row h = horizon h (1 = impact quarter)
}

## Full pipeline on a given sample
run_model <- function(d, p, covid = cfg$covid) {
  d  <- prepare(d)
  ex <- if (covid == "dummies") covid_dummies(d$tq) else NULL
  fit <- est_var(cbind(dy = d$dy, u = d$u), p, ex)
  id  <- bq_identify(fit$A, fit$Sigma)
  irf <- struct_irf(fit$A, id$B0, cfg$H)
  list(d = d, fit = fit, id = id, irf = irf, fevd = fevd(irf),
       root = max_root(fit$A), tq = d$tq[(p + 1):nrow(d)])
}

## ===========================================================================
## 3. LAG SELECTION AND DIAGNOSTICS
## ===========================================================================
## Information criteria computed on a common sample (first pmax obs dropped),
## following Lutkepohl (2005): IC(p) = ln|Sigma_ML(p)| + c_T * p K^2 / T
lag_select <- function(d, pmax = cfg$pmax, covid = cfg$covid) {
  d <- prepare(d)
  Y <- cbind(d$dy, d$u); T <- nrow(Y); K <- 2
  ex <- if (covid == "dummies") covid_dummies(d$tq) else NULL
  res <- t(sapply(1:pmax, function(p) {
    Ys <- Y[(pmax + 1 - p):T, , drop = FALSE]
    es <- if (is.null(ex)) NULL else ex[(pmax + 1 - p):T, , drop = FALSE]
    fit <- est_var(Ys, p, es)
    n <- fit$n
    ld <- log(det(crossprod(fit$U) / n))
    c(p = p, AIC = ld + 2 * p * K^2 / n, BIC = ld + log(n) * p * K^2 / n,
      HQ = ld + 2 * log(log(n)) * p * K^2 / n)
  }))
  as.data.frame(res)
}

## Multivariate portmanteau test (adjusted Ljung-Box) for residual autocorrelation
portmanteau <- function(U, p, hmax = 16) {
  n <- nrow(U); K <- ncol(U); U <- scale(U, scale = FALSE)
  C0i <- solve(crossprod(U) / n)
  Q <- 0
  for (h in 1:hmax) {
    Ch <- crossprod(U[(h + 1):n, , drop = FALSE], U[1:(n - h), , drop = FALSE]) / n
    Q  <- Q + sum(diag(t(Ch) %*% C0i %*% Ch %*% C0i)) / (n - h)
  }
  Q <- n^2 * Q; df <- K^2 * (hmax - p)
  c(Q = Q, df = df, pvalue = 1 - pchisq(Q, df))
}

## Heteroskedasticity-robust LM test for residual autocorrelation
## (Wooldridge's robust LM procedure, applied equation by equation):
##   1) regress the h lags of BOTH residuals on the VAR regressors X -> residuals R
##   2) regress 1 on (e_t * R_t) without constant;  LM = n - SSR  ~ chi2(2h)
## Unlike the portmanteau test, it remains valid when the residual variance
## changes over time (Great Moderation, Covid). Monte Carlo check on simulated
## heteroskedastic VARs: rejection rate between 3% and 5% at the 5% level.
## Returns the p-values for the output-growth and unemployment equations.
lm_robust <- function(fit, h) {
  U <- fit$U; Y <- fit$Y; p <- fit$p; T <- nrow(Y)
  X <- matrix(1, T - p, 1)
  if (!is.null(fit$exog)) X <- cbind(X, fit$exog[(p + 1):T, , drop = FALSE])
  for (j in 1:p) X <- cbind(X, Y[(p + 1 - j):(T - j), , drop = FALSE])
  L <- do.call(cbind, lapply(1:h, function(k) rbind(matrix(0, k, 2), U[1:(nrow(U) - k), ])))
  R <- L - X %*% solve(crossprod(X), crossprod(X, L))
  sapply(1:2, function(k) {
    M <- R * U[, k]; one <- rep(1, nrow(M))
    g <- solve(crossprod(M), crossprod(M, one))
    1 - pchisq(nrow(M) - sum((one - M %*% g)^2), 2 * h)
  })
}

choose_p <- function(ic, rule = cfg$lag_rule) {
  if (is.numeric(rule)) return(rule)
  ic$p[which.min(ic[[rule]])]
}

## ===========================================================================
## 4. BOOTSTRAP CONFIDENCE BANDS (recursive-design residual bootstrap)
## ===========================================================================
## Build artificial series recursively from the estimated VAR with the observed
## initial values, re-estimate, re-identify. Draws with an explosive VAR
## (max root >= 1) are discarded.
## Schemes for the artificial residuals:
##  - "iid" (baseline): residuals resampled with replacement.
##  - "mbb": residual-based moving block bootstrap of Bruggemann, Jentsch and
##    Trenkler (2016): blocks of consecutive residuals are resampled and
##    centred position by position. It keeps local volatility patterns and,
##    unlike the wild bootstrap, gives valid inference on Sigma, hence on B0
##    and on structural impulse responses, under conditional heteroskedasticity.
##  - "wild": residuals multiplied by Rademacher weights (+1/-1). Kept for
##    reference only: with these weights the squared residuals are unchanged,
##    so the uncertainty on Sigma (and on the impact matrix) is understated.
mbb_resid <- function(U, l) {
  n <- nrow(U); nb <- ceiling(n / l)
  starts <- sample(1:(n - l + 1), nb, replace = TRUE)
  idx <- as.vector(sapply(starts, function(s) s:(s + l - 1)))[1:n]
  cm  <- t(sapply(0:(l - 1), function(s) colMeans(U[(1 + s):(n - l + 1 + s), , drop = FALSE])))
  U[idx, , drop = FALSE] - cm[rep(1:l, nb)[1:n], , drop = FALSE]
}
bootstrap <- function(m, nboot = cfg$nboot, seed = cfg$seed) {
  set.seed(seed)
  fit <- m$fit; p <- fit$p; Y <- fit$Y; T <- nrow(Y); H <- cfg$H
  U <- scale(fit$U, scale = FALSE)
  ex <- fit$exog
  draws <- list(y = array(NA, c(nboot, H + 1, 2)), u = array(NA, c(nboot, H + 1, 2)),
                fy = array(NA, c(nboot, H + 1, 2)), fu = array(NA, c(nboot, H + 1, 2)))
  keep <- logical(nboot)
  for (b in 1:nboot) {
    Us <- switch(cfg$boot,
                 iid  = U[sample(nrow(U), replace = TRUE), , drop = FALSE],
                 mbb  = mbb_resid(fit$U, if (is.null(cfg$block)) round(nrow(fit$U)^(1/3)) else cfg$block),
                 wild = fit$U * sample(c(-1, 1), nrow(U), replace = TRUE))
    Ys <- Y
    for (t in (p + 1):T) {
      x <- 1
      if (!is.null(ex)) x <- c(x, ex[t, ])
      for (j in 1:p) x <- c(x, Ys[t - j, ])
      Ys[t, ] <- x %*% fit$B + Us[t - p, ]
    }
    fb <- est_var(Ys, p, ex)
    if (max_root(fb$A) >= 1) next
    ib <- struct_irf(fb$A, bq_identify(fb$A, fb$Sigma)$B0, H)
    fv <- fevd(ib)
    draws$y[b, , ] <- ib$y; draws$u[b, , ] <- ib$u
    draws$fy[b, , ] <- fv$y; draws$fu[b, , ] <- fv$u
    keep[b] <- TRUE
  }
  lapply(draws, function(a) a[keep, , , drop = FALSE])
}

## Percentile bands: returns list(level -> array[h, shock, lower/upper])
bands <- function(a, levels = cfg$bands) {
  lapply(setNames(levels, levels), function(lv) {
    pr <- c((1 - lv) / 2, 1 - (1 - lv) / 2)
    out <- array(NA, c(dim(a)[2], 2, 2))
    for (s in 1:2) out[, s, ] <- t(apply(a[, , s], 2, quantile, probs = pr, na.rm = TRUE))
    out
  })
}

## ===========================================================================
## 5. HISTORICAL DECOMPOSITION
## ===========================================================================
## Structural shocks e_t = B0^{-1} u_t. Contribution of shock j to variable k at
## date t: sum_{i=0}^{t-1} Theta_i[k,j] e_{t-i,j}. The rest (deterministic terms
## + initial conditions) is the baseline. For output, contributions to growth
## are cumulated to obtain contributions to the log level.
hist_decomp <- function(m) {
  fit <- m$fit; n <- fit$n
  e <- fit$U %*% t(solve(m$id$B0))
  Psi <- ma_coefs(fit$A, n - 1)
  contrib <- array(0, c(n, 2, 2))                # [t, variable(dy,u), shock]
  for (t in 1:n) for (i in 0:(t - 1)) {
    Th <- Psi[[i + 1]] %*% m$id$B0
    contrib[t, , ] <- contrib[t, , ] + sweep(Th, 2, e[t - i, ], `*`)
  }
  list(tq = m$tq, e = e,
       dy = contrib[, 1, ], y = apply(contrib[, 1, ], 2, cumsum), u = contrib[, 2, ],
       u_actual = fit$Y[(fit$p + 1):nrow(fit$Y), 2])
}

## Change over each NBER recession (peak -> trough) attributed to each shock.
## "unemp_other" = deterministic terms, Covid dummies and initial conditions.
episode_table <- function(hd) {
  rows <- lapply(seq_len(nrow(nber)), function(r) {
    i0 <- which(abs(hd$tq - nber$peak[r]) < 1e-8)
    i1 <- which(abs(hd$tq - nber$trough[r]) < 1e-8)
    if (length(i0) == 0 || length(i1) == 0) return(NULL)
    data.frame(episode = paste(qlab(nber$peak[r]), "-", qlab(nber$trough[r])),
               output_supply = hd$y[i1, 1] - hd$y[i0, 1],
               output_demand = hd$y[i1, 2] - hd$y[i0, 2],
               unemp_supply  = hd$u[i1, 1] - hd$u[i0, 1],
               unemp_demand  = hd$u[i1, 2] - hd$u[i0, 2],
               unemp_actual  = hd$u_actual[i1] - hd$u_actual[i0],
               unemp_other   = (hd$u_actual[i1] - hd$u_actual[i0]) -
                 (hd$u[i1, 1] - hd$u[i0, 1]) - (hd$u[i1, 2] - hd$u[i0, 2]))
  })
  do.call(rbind, rows)
}

## ===========================================================================
## 6. PLOTTING HELPERS (base graphics -> PNG)
## ===========================================================================
col_s <- "#1f4e9c"; col_d <- "#c0392b"

plot_irf_panel <- function(resp, bd, title, ylab, col) {
  h <- 0:(length(resp) - 1)
  yl <- range(c(resp, unlist(lapply(bd, function(b) b)), 0), na.rm = TRUE)
  plot(h, resp, type = "n", ylim = yl, main = title, xlab = "Quarters", ylab = ylab)
  lv <- names(bd)
  alph <- c("33", "66")[seq_along(lv)]
  for (k in rev(seq_along(lv))) {
    b <- bd[[k]]
    polygon(c(h, rev(h)), c(b[, 1], rev(b[, 2])), col = paste0(col, alph[k]), border = NA)
  }
  abline(h = 0, lty = 3)
  lines(h, resp, lwd = 2, col = col)
}

plot_irfs <- function(m, bt, file, tag = "") {
  by <- bands(bt$y); bu <- bands(bt$u)
  sub <- function(b, s) lapply(b, function(x) x[, s, ])
  png(file, width = 1800, height = 1400, res = 200)
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  plot_irf_panel(m$irf$y[, 1], sub(by, 1), "Output (log level) - supply shock", "%", col_s)
  plot_irf_panel(m$irf$y[, 2], sub(by, 2), "Output (log level) - demand shock", "%", col_d)
  plot_irf_panel(m$irf$u[, 1], sub(bu, 1), "Unemployment - supply shock", "pp", col_s)
  plot_irf_panel(m$irf$u[, 2], sub(bu, 2), "Unemployment - demand shock", "pp", col_d)
  mtext(tag, side = 3, outer = TRUE, line = -1.2, cex = 0.8)
  invisible(dev.off())
}

plot_fevd <- function(m, bt, file) {
  bfy <- bands(bt$fy, 0.90)[[1]]; bfu <- bands(bt$fu, 0.90)[[1]]
  h <- 1:(cfg$H + 1)
  png(file, width = 1800, height = 800, res = 200)
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  for (v in c("y", "u")) {
    bb <- if (v == "y") bfy else bfu
    plot(h, 100 * m$fevd[[v]][, 2], type = "n", ylim = c(0, 100),
         main = paste("Share of demand shocks -", ifelse(v == "y", "output", "unemployment")),
         xlab = "Horizon (quarters)", ylab = "%")
    polygon(c(h, rev(h)), 100 * c(bb[, 2, 1], rev(bb[, 2, 2])), col = paste0(col_d, "33"), border = NA)
    lines(h, 100 * m$fevd[[v]][, 2], lwd = 2, col = col_d)
    abline(h = 50, lty = 3)
  }
  invisible(dev.off())
}

shade_recessions <- function(yl) {
  for (r in seq_len(nrow(nber)))
    rect(nber$peak[r], yl[1], nber$trough[r], yl[2], col = "grey88", border = NA)
}

plot_hd <- function(hd, file) {
  png(file, width = 2000, height = 1500, res = 200)
  par(mfrow = c(2, 1), mar = c(3, 4, 3, 1))
  yl <- range(hd$y); plot(hd$tq, hd$y[, 1], type = "n", ylim = yl, xlab = "", ylab = "%",
                          main = "Historical decomposition - log output level (contributions)")
  shade_recessions(yl); abline(h = 0, lty = 3)
  lines(hd$tq, hd$y[, 1], col = col_s, lwd = 1.6); lines(hd$tq, hd$y[, 2], col = col_d, lwd = 1.6)
  legend("topleft", c("Supply", "Demand"), col = c(col_s, col_d), lwd = 2, bty = "n")
  yl <- range(hd$u); plot(hd$tq, hd$u[, 1], type = "n", ylim = yl, xlab = "", ylab = "pp",
                          main = "Historical decomposition - unemployment rate (contributions)")
  shade_recessions(yl); abline(h = 0, lty = 3)
  lines(hd$tq, hd$u[, 1], col = col_s, lwd = 1.6); lines(hd$tq, hd$u[, 2], col = col_d, lwd = 1.6)
  invisible(dev.off())
}

fevd_table <- function(m, label) {
  hs <- cfg$fevd_h
  data.frame(model = label, horizon = hs,
             output_demand_share = round(100 * m$fevd$y[hs, 2], 1),
             unemp_demand_share  = round(100 * m$fevd$u[hs, 2], 1))
}

## ===========================================================================
## 7. BASELINE: FULL SAMPLE
## ===========================================================================
d_full <- if (cfg$covid == "exclude") dat[dat$tq <= 2019.75, ] else dat

ic <- lag_select(d_full)
p_base <- choose_p(ic)
cat("\nLag selection (full sample):\n"); print(round(ic, 4))
cat("AIC ->", ic$p[which.min(ic$AIC)], "| BIC ->", ic$p[which.min(ic$BIC)],
    "| HQ ->", ic$p[which.min(ic$HQ)], "| retained p =", p_base, "\n")
write.csv(ic, file.path(cfg$out_dir, "lag_selection.csv"), row.names = FALSE)

base <- run_model(d_full, p_base)
pt <- portmanteau(base$fit$U, p_base)
cat("Max root of companion matrix:", round(base$root, 3), "\n")
cat("Portmanteau test (16 lags, assumes constant variance): Q =", round(pt["Q"], 1),
    " df =", pt["df"], " p-value =", round(pt["pvalue"], 3), "\n")
diag_tab <- t(sapply(c(1, 2, 4, 8), function(h) c(lags = h, round(lm_robust(base$fit, h), 3))))
colnames(diag_tab) <- c("lags", "p_dy_equation", "p_u_equation")
cat("Heteroskedasticity-robust LM test (Wooldridge), p-values:\n"); print(diag_tab, row.names = FALSE)
write.csv(diag_tab, file.path(cfg$out_dir, "residual_tests.csv"), row.names = FALSE)
cat("Impact matrix B0 (rows: dy, u ; cols: supply, demand):\n"); print(round(base$id$B0, 3))
cat("Long-run matrix (rows: output level, u):\n"); print(round(base$id$LR, 3))

cat("\nBootstrapping (", cfg$nboot, "draws ) ...\n")
bt_base <- bootstrap(base)
cat("Valid draws:", dim(bt_base$y)[1], "\n")

plot_irfs(base, bt_base, file.path(cfg$out_dir, "irf_baseline.png"),
          paste0("Baseline: ", qlab(min(base$tq)), "-", qlab(max(base$tq)), ", p = ", p_base))
plot_fevd(base, bt_base, file.path(cfg$out_dir, "fevd_baseline.png"))
fb90 <- list(y = bands(bt_base$fy, 0.90)[[1]], u = bands(bt_base$fu, 0.90)[[1]])
write.csv(round(data.frame(horizon = 1:(cfg$H + 1),
                           output_demand = 100 * base$fevd$y[, 2], output_lo = 100 * fb90$y[, 2, 1], output_hi = 100 * fb90$y[, 2, 2],
                           unemp_demand  = 100 * base$fevd$u[, 2], unemp_lo  = 100 * fb90$u[, 2, 1], unemp_hi  = 100 * fb90$u[, 2, 2]), 1),
          file.path(cfg$out_dir, "fevd_baseline_bands.csv"), row.names = FALSE)

## Tables with point estimates and 90% bands
irf_tab <- function(m, bt) {
  b9 <- list(y = bands(bt$y, 0.90)[[1]], u = bands(bt$u, 0.90)[[1]])
  h <- 0:cfg$H
  data.frame(h = h,
             y_supply = m$irf$y[, 1], y_supply_lo = b9$y[, 1, 1], y_supply_hi = b9$y[, 1, 2],
             y_demand = m$irf$y[, 2], y_demand_lo = b9$y[, 2, 1], y_demand_hi = b9$y[, 2, 2],
             u_supply = m$irf$u[, 1], u_supply_lo = b9$u[, 1, 1], u_supply_hi = b9$u[, 1, 2],
             u_demand = m$irf$u[, 2], u_demand_lo = b9$u[, 2, 1], u_demand_hi = b9$u[, 2, 2])
}
write.csv(round(irf_tab(base, bt_base), 4), file.path(cfg$out_dir, "irf_baseline.csv"), row.names = FALSE)

## Robustness of the bands to the bootstrap scheme: the baseline bands are
## recomputed with the moving block bootstrap (valid under conditional
## heteroskedasticity, Bruggemann, Jentsch and Trenkler, 2016), or with the iid
## bootstrap if the MBB is the main scheme.
alt <- if (cfg$boot == "mbb") "iid" else "mbb"
old_boot <- cfg$boot; cfg$boot <- alt
bt_alt <- bootstrap(base)
cfg$boot <- old_boot
write.csv(round(irf_tab(base, bt_alt), 4),
          file.path(cfg$out_dir, paste0("irf_baseline_", alt, ".csv")), row.names = FALSE)
fa90 <- list(y = bands(bt_alt$fy, 0.90)[[1]], u = bands(bt_alt$fu, 0.90)[[1]])
write.csv(round(data.frame(horizon = 1:(cfg$H + 1),
                           output_lo = 100 * fa90$y[, 2, 1], output_hi = 100 * fa90$y[, 2, 2],
                           unemp_lo  = 100 * fa90$u[, 2, 1], unemp_hi  = 100 * fa90$u[, 2, 2]), 1),
          file.path(cfg$out_dir, paste0("fevd_baseline_bands_", alt, ".csv")), row.names = FALSE)
cat("Baseline bands also computed with the ", alt, " bootstrap (files *_", alt, ".csv)\n", sep = "")

fv <- fevd_table(base, "baseline")
cat("\nFEVD - share of DEMAND shocks (%):\n"); print(fv[, -1], row.names = FALSE)

## Historical decomposition + episodes
hd <- hist_decomp(base)
plot_hd(hd, file.path(cfg$out_dir, "historical_decomposition.png"))
ep <- episode_table(hd)
cat("\nRecession episodes (peak -> trough), contributions:\n")
ep_print <- ep
ep_print[, -1] <- round(ep_print[, -1], 2)
print(ep_print, row.names = FALSE)
write.csv(ep, file.path(cfg$out_dir, "episodes.csv"), row.names = FALSE)
write.csv(data.frame(quarter = qlab(hd$tq), y_supply = hd$y[, 1], y_demand = hd$y[, 2],
                     u_supply = hd$u[, 1], u_demand = hd$u[, 2],
                     shock_supply = hd$e[, 1], shock_demand = hd$e[, 2]),
          file.path(cfg$out_dir, "historical_decomposition.csv"), row.names = FALSE)

## ===========================================================================
## 8. SUB-SAMPLES AND ROBUSTNESS
## ===========================================================================
## Careful with small samples: with p lags, each equation has 1 + 2p
## coefficients, plus one per Covid dummy present in the sample. The bands
## widen and the long-run restriction (which relies on the sum of the AR
## coefficients) becomes imprecise.
sub_spec <- list(
  list(lab = "BQ original 1950Q2-1987Q4 (p=8, BQ detrending)", from = 1950.25, to = 1987.75,
       p = 8, dy = "break1974", u = "linear", covid = "none"),
  list(lab = "Pre-Great Moderation 1948-1983", from = 1948.00, to = 1983.75, p = p_base,
       covid = "none"),
  list(lab = "Great Moderation, pre-Covid 1984-2019", from = 1984.00, to = 2019.75, p = p_base,
       covid = "none"),
  list(lab = "1984-2025 (Covid dummies)", from = 1984.00, to = 2025.75, p = p_base,
       covid = "dummies"),
  list(lab = "Recent 2000-2025 (Covid dummies)", from = 2000.00, to = 2025.75, p = p_base,
       covid = "dummies"),
  list(lab = "Robustness: full sample, Covid excluded", from = 0, to = 2019.75, p = p_base,
       covid = "none"),
  list(lab = "Robustness: full sample, p = 4", from = 0, to = 2025.75, p = 4, covid = cfg$covid),
  list(lab = "Robustness: full sample, p = 8", from = 0, to = 2025.75, p = 8, covid = cfg$covid),
  list(lab = "Robustness: full sample, BQ detrending", from = 0, to = 2025.75, p = p_base,
       dy = "break1974", u = "linear", covid = cfg$covid),
  list(lab = "Robustness: raw CNP16OV (no jump correction)", from = 0, to = 2025.75,
       p = p_base, covid = cfg$covid, pop = "cnp16_raw"),
  list(lab = "Robustness: BEA total population", from = 0, to = 2025.75,
       p = p_base, covid = cfg$covid, pop = "bea"),
  ## Sub-samples with their own lag length (AIC, max 8 lags)
  list(lab = "AIC lags: 1948-1983", from = 1948.00, to = 1983.75, p = "AIC", covid = "none"),
  list(lab = "AIC lags: 1984-2019", from = 1984.00, to = 2019.75, p = "AIC", covid = "none"),
  list(lab = "AIC lags: 1984-2025", from = 1984.00, to = 2025.75, p = "AIC", covid = "dummies"),
  list(lab = "AIC lags: 2000-2025", from = 2000.00, to = 2025.75, p = "AIC", covid = "dummies")
)

sub_res <- list(); fevd_all <- fv
for (s in sub_spec) {
  src <- if (is.null(s$pop)) dat else build_data(s$pop, verbose = FALSE)
  if (is.null(src)) { cat("\n", s$lab, ": population series not available, skipped"); next }
  ds <- src[src$tq >= s$from - 1e-8 & src$tq <= s$to + 1e-8, ]
  old <- cfg; cfg$detrend_dy <- if (is.null(s$dy)) "none" else s$dy
  cfg$detrend_u <- if (is.null(s$u)) "none" else s$u
  ics <- lag_select(ds, pmax = min(cfg$pmax, 8), covid = s$covid)
  ps  <- if (identical(s$p, "AIC")) ics$p[which.min(ics$AIC)] else s$p
  if (identical(s$p, "AIC")) s$lab <- paste0(s$lab, " (p=", ps, ")")
  m <- run_model(ds, ps, covid = s$covid)
  cfg <- old
  pv <- portmanteau(m$fit$U, ps)["pvalue"]
  lm4 <- min(lm_robust(m$fit, 4))
  cat(sprintf("\n%-50s n=%3d  p=%d  maxroot=%.3f  portm. p=%.3f  robust LM(4) p=%.3f  (AIC->%d, BIC->%d)",
              s$lab, m$fit$n, ps, m$root, pv, lm4,
              ics$p[which.min(ics$AIC)], ics$p[which.min(ics$BIC)]))
  sub_res[[s$lab]] <- m
  fevd_all <- rbind(fevd_all, fevd_table(m, s$lab))
}
cat("\n")
write.csv(fevd_all, file.path(cfg$out_dir, "fevd_all_models.csv"), row.names = FALSE)

## Bootstrap bands for the sub-samples used in the report (fewer draws)
for (lab in names(sub_res)[1:5]) {
  bt <- bootstrap(sub_res[[lab]], nboot = max(200, cfg$nboot %/% 2))
  fn <- paste0("irf_", gsub("[^A-Za-z0-9]+", "_", lab), ".png")
  plot_irfs(sub_res[[lab]], bt, file.path(cfg$out_dir, fn), lab)
  write.csv(round(irf_tab(sub_res[[lab]], bt), 4), file.path(cfg$out_dir, sub("png$", "csv", fn)),
            row.names = FALSE)
}

## Overlay of point IRFs across sub-samples
png(file.path(cfg$out_dir, "irf_subsamples_overlay.png"), width = 1800, height = 1400, res = 200)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
pal <- c("black", "#e67e22", "#27ae60", "#8e44ad", "#16a085", "#7f8c8d")
mods <- c(list(Baseline = base), sub_res[1:5])
for (v in c("y", "u")) for (s in 1:2) {
  rr <- sapply(mods, function(m) m$irf[[v]][, s])
  matplot(0:cfg$H, rr, type = "l", lty = 1, lwd = c(2.5, rep(1.5, 5)), col = pal,
          xlab = "Quarters", ylab = ifelse(v == "y", "%", "pp"),
          main = paste(ifelse(v == "y", "Output (log level)", "Unemployment"), "-",
                       ifelse(s == 1, "supply", "demand"), "shock"))
  abline(h = 0, lty = 3)
  if (v == "y" && s == 2)
    legend("topright", c("Baseline", "BQ 1950-87", "1948-83", "1984-2019", "1984-2025",
                         "2000-2025"), col = pal, lty = 1, lwd = 2, cex = 0.7, bty = "n")
}
invisible(dev.off())

## Data vintage: FRED series are revised over time, so results depend on the
## download date. The CSV files in "data/" are the exact vintage used; keep them
## with the code to make the results reproducible.
vint_all <- if (file.exists(vintage_file())) read.csv(vintage_file(), stringsAsFactors = FALSE) else
  data.frame(series = character(0), downloaded = character(0))
vint <- do.call(rbind, lapply(c("GDPC1", "CNP16OV", "UNRATE", "B230RC0Q173SBEA"), function(id) {
  if (!file.exists(file.path(cfg$data_dir, paste0(id, ".csv")))) return(NULL)
  d <- vint_all$downloaded[vint_all$series == id]
  data.frame(series = id, downloaded = if (length(d)) d[1] else "unknown")
}))
write.csv(vint, file.path(cfg$out_dir, "data_vintage.csv"), row.names = FALSE)
cat("Data vintage (download dates):\n"); print(vint, row.names = FALSE)

cat("\nDone. Figures and tables are in:", cfg$out_dir, "\n")