# Extended calibration study for the maximal SSMD (supplement to the revised manuscript)
#   theta = sqrt( m' Sigma_*^{-1} m ),  Sigma_* = Sigma1 + Sigma2 - Sigma12 - Sigma12'
# Situations: (a) independent, equal covariance; (b) independent, unequal covariance;
#             (c) paired / correlated.
# Adds to coverage_sim.R (which gives Table S1 with bootstrap intervals):
#   S2  non-normal data (heavy-tailed t5, skewed lognormal)
#   S3  unbalanced group sizes (n1 != n2), with three noncentrality-to-SSMD maps for situation (b)
#   S4  null and borderline effects (true maximal SSMD = 0, 0.5, 1)
#   S5  large-sample (Wald) intervals: the corrected variance vs the variance of the original Appendix C
#   S6  fixed-direction SSMD: unbiased estimators and noncentral-t intervals
# Usage: Rscript coverage_sim_extended.R [R_REP] ; results are written to results_S*.csv
suppressMessages(library(MASS))
library(parallel)

args  <- commandArgs(trailingOnly = TRUE)
R_REP <- if (length(args) >= 1) as.integer(args[1]) else 1000
alpha <- 0.05
z975  <- qnorm(1 - alpha / 2)
NCORE <- max(1L, detectCores())

ar1   <- function(k, rho) rho^abs(outer(1:k, 1:k, "-"))
msqrt <- function(A) { e <- eigen(A, symmetric = TRUE)
  e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(A)) %*% t(e$vectors) }

# ---- settings: same covariance structures as coverage_sim.R --------------------------------
make_setting <- function(sit, k, theta0) {
  S1 <- ar1(k, 0.5)
  if (sit == "a") { S2 <- S1; S12 <- matrix(0, k, k) }
  if (sit == "b") { S2 <- 3 * ar1(k, 0.2); S12 <- matrix(0, k, k) }
  if (sit == "c") { S2 <- 2 * ar1(k, 0.3); S12 <- 0.6 * msqrt(S1) %*% msqrt(S2) }
  Sst <- S1 + S2 - S12 - t(S12)
  m0 <- rep(1, k)
  m  <- m0 * theta0 / sqrt(drop(t(m0) %*% solve(Sst, m0)))
  J  <- rbind(cbind(S1, S12), cbind(t(S12), S2))
  list(sit = sit, k = k, theta0 = theta0, m = m, S1 = S1, S2 = S2,
       R1 = msqrt(S1), R2 = msqrt(S2), RJ = msqrt(J))
}

# standardized innovations (mean 0, variance 1) of the chosen shape
innov <- function(n, p, dist) {
  if (dist == "normal") return(matrix(rnorm(n * p), n, p))
  if (dist == "t5")     return(matrix(rt(n * p, 5) / sqrt(5 / 3), n, p))
  if (dist == "lnorm0.5" || dist == "lnorm1") {
    s <- if (dist == "lnorm0.5") 0.5 else 1
    mu <- exp(s^2 / 2); sd <- sqrt((exp(s^2) - 1) * exp(s^2))
    return(matrix((exp(s * rnorm(n * p)) - mu) / sd, n, p))
  }
  stop("unknown dist")
}

gen <- function(st, n1, n2, dist) {
  k <- st$k
  if (st$sit == "c") {
    Z <- innov(n1, 2 * k, dist) %*% st$RJ
    list(X1 = sweep(Z[, 1:k, drop = FALSE], 2, st$m, "+"), X2 = Z[, k + 1:k, drop = FALSE])
  } else {
    list(X1 = sweep(innov(n1, k, dist) %*% st$R1, 2, st$m, "+"),
         X2 = innov(n2, k, dist) %*% st$R2)
  }
}

# ---- invert the noncentral F for its noncentrality ----------------------------------------
ncp_ci <- function(Fobs, df1, df2) {
  f <- function(l, p) pf(Fobs, df1, df2, ncp = l) - p
  hi_lim <- 10; while (pf(Fobs, df1, df2, ncp = hi_lim) > alpha / 2) hi_lim <- hi_lim * 2
  lo <- if (pf(Fobs, df1, df2, ncp = 0) <= 1 - alpha / 2) 0 else uniroot(f, c(0, hi_lim), p = 1 - alpha / 2, tol = 1e-9)$root
  hi <- if (pf(Fobs, df1, df2, ncp = 0) <= alpha / 2) 0 else uniroot(f, c(0, hi_lim), p = alpha / 2, tol = 1e-9)$root
  c(lo, hi)
}

tr <- function(M) sum(diag(M))

# ---- everything computed on one data set --------------------------------------------------
analyse <- function(sit, X1, X2) {
  k <- ncol(X1); n1 <- nrow(X1); n2 <- nrow(X2)
  out <- c(plug = NA, bc = NA, bc0 = NA, lo = NA, hi = NA, lam0 = NA,
           lo_h = NA, hi_h = NA, lo_n1 = NA, hi_n1 = NA, lo_ky = NA, hi_ky = NA,
           se_new = NA, se_old = NA)
  if (sit == "a") {
    nu <- n1 + n2 - 2
    Sp <- ((n1 - 1) * cov(X1) + (n2 - 1) * cov(X2)) / nu
    d <- colMeans(X1) - colMeans(X2); D2 <- drop(crossprod(d, solve(Sp, d)))
    th <- sqrt(D2 / 2)
    D2u <- (nu - k - 1) / nu * D2 - k * (n1 + n2) / (n1 * n2)
    T2 <- n1 * n2 / (n1 + n2) * D2; Fobs <- (nu - k + 1) / (k * nu) * T2
    lam <- ncp_ci(Fobs, k, nu - k + 1)
    ci <- sqrt((n1 + n2) / (2 * n1 * n2) * lam)
    out[c("plug", "bc", "bc0", "lo", "hi", "lam0")] <- c(th, sqrt(max(D2u, 0) / 2), D2u <= 0, ci, lam[1] == 0)
    u <- solve(2 * Sp, d); V <- Sp * (1 / n1 + 1 / n2)
    mean_part <- drop(t(u) %*% V %*% u) / th^2                 # = (1/n1 + 1/n2)/2
    out["se_old"] <- sqrt(mean_part)
    out["se_new"] <- sqrt(mean_part + th^2 / (2 * nu))
  } else if (sit == "c") {
    D <- X1 - X2; n <- n1; nu <- n - 1
    d <- colMeans(D); S <- cov(D); D2 <- drop(crossprod(d, solve(S, d)))
    th <- sqrt(D2)
    D2u <- (nu - k - 1) / nu * D2 - k / n
    T2 <- n * D2; Fobs <- (n - k) / (k * (n - 1)) * T2
    lam <- ncp_ci(Fobs, k, n - k)
    ci <- sqrt(lam / n)
    out[c("plug", "bc", "bc0", "lo", "hi", "lam0")] <- c(th, sqrt(max(D2u, 0)), D2u <= 0, ci, lam[1] == 0)
    out["se_old"] <- sqrt(1 / n)
    out["se_new"] <- sqrt(1 / n + th^2 / (2 * nu))
  } else {                                      # (b) Nel-van der Merwe
    S1 <- cov(X1); S2 <- cov(X2); A1 <- S1 / n1; A2 <- S2 / n2; Se <- A1 + A2
    d <- colMeans(X1) - colMeans(X2)
    Sst <- S1 + S2
    th2 <- drop(crossprod(d, solve(Sst, d))); th <- sqrt(th2)
    T2 <- drop(crossprod(d, solve(Se, d)))
    nuNM <- (tr(Se %*% Se) + tr(Se)^2) /
      ((tr(A1 %*% A1) + tr(A1)^2) / (n1 - 1) + (tr(A2 %*% A2) + tr(A2)^2) / (n2 - 1))
    Fobs <- (nuNM - k + 1) / (k * nuNM) * T2
    lam <- ncp_ci(Fobs, k, nuNM - k + 1)
    ci   <- sqrt(lam * th2 / T2)                         # ratio map (recommended)
    ci_h <- sqrt(lam * (n1 + n2) / (2 * n1 * n2))        # harmonic-mean map
    ci_1 <- sqrt(lam / n1)                               # map of the original code (exact when n1 = n2)
    # Krishnamoorthy-Yu (2004) affine-invariant modification of the degrees of freedom
    Si <- solve(Se); B1 <- A1 %*% Si; B2 <- A2 %*% Si
    nuKY <- (k + k^2) / ((tr(B1 %*% B1) + tr(B1)^2) / (n1 - 1) + (tr(B2 %*% B2) + tr(B2)^2) / (n2 - 1))
    FobsK <- (nuKY - k + 1) / (k * nuKY) * T2
    ci_k <- sqrt(ncp_ci(FobsK, k, nuKY - k + 1) * th2 / T2)
    out[c("plug", "lo", "hi", "lam0", "lo_h", "hi_h", "lo_n1", "hi_n1")] <-
      c(th, ci, lam[1] == 0, ci_h, ci_1)
    out[c("lo_ky", "hi_ky")] <- ci_k
    u <- solve(Sst, d)
    mean_part <- drop(t(u) %*% Se %*% u) / th2
    cov_part  <- ((drop(t(u) %*% S1 %*% u))^2 / (n1 - 1) + (drop(t(u) %*% S2 %*% u))^2 / (n2 - 1)) / (2 * th2)
    out["se_old"] <- sqrt(mean_part)
    out["se_new"] <- sqrt(mean_part + cov_part)
  }
  out
}

run_setting <- function(sit, k, n1, n2, theta0, dist, reps = R_REP) {
  st <- make_setting(sit, k, theta0)
  if (sit == "c") n2 <- n1
  res <- do.call(rbind, mclapply(seq_len(reps), function(r) {
    g <- gen(st, n1, n2, dist); analyse(sit, g$X1, g$X2) }, mc.cores = NCORE, mc.set.seed = TRUE))
  cv <- function(lo, hi) mean(lo <= theta0 & theta0 <= hi, na.rm = TRUE)
  data.frame(sit = sit, k = k, n1 = n1, n2 = n2, theta = theta0, dist = dist,
    plugin_mean = mean(res[, "plug"]), bc_mean = mean(res[, "bc"]),
    bc_trunc = mean(res[, "bc0"]),
    cov_exact = cv(res[, "lo"], res[, "hi"]), width_exact = mean(res[, "hi"] - res[, "lo"]),
    lam_lo0 = mean(res[, "lam0"]),
    cov_harm = cv(res[, "lo_h"], res[, "hi_h"]), cov_n1map = cv(res[, "lo_n1"], res[, "hi_n1"]), cov_ky = cv(res[, "lo_ky"], res[, "hi_ky"]),
    sd_plugin = sd(res[, "plug"]), se_new = mean(res[, "se_new"]), se_old = mean(res[, "se_old"]),
    cov_wald_new = cv(res[, "plug"] - z975 * res[, "se_new"], res[, "plug"] + z975 * res[, "se_new"]),
    cov_wald_old = cv(res[, "plug"] - z975 * res[, "se_old"], res[, "plug"] + z975 * res[, "se_old"]))
}

RNGkind("L'Ecuyer-CMRG"); set.seed(20261217)
runs <- function(grid, file) {
  out <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) with(grid[i, ],
           run_setting(sit, k, n1, n2, theta, dist))))
  write.csv(out, file, row.names = FALSE); cat("wrote", file, "\n"); out
}

# S2: non-normal sensitivity (true maximal SSMD = 2, balanced)
g2 <- expand.grid(n1 = c(20, 50), k = c(2, 5), sit = c("a", "b", "c"),
                  dist = c("normal", "t5", "lnorm0.5", "lnorm1"), theta = 2, stringsAsFactors = FALSE)
g2$n2 <- g2$n1
S2 <- runs(g2, "results_S2_nonnormal.csv")

# S3: unbalanced group sizes (situations a and b; normal)
nn <- data.frame(n1 = c(10, 40, 20, 60), n2 = c(40, 10, 60, 20))
g3 <- merge(merge(nn, data.frame(k = c(2, 5))), data.frame(sit = c("a", "b"), stringsAsFactors = FALSE))
g3$theta <- 2; g3$dist <- "normal"
S3 <- runs(g3, "results_S3_unbalanced.csv")

# S4: null and borderline effects (normal, balanced)
g4 <- expand.grid(n1 = c(20, 50), k = c(2, 5), sit = c("a", "b", "c"), theta = c(0, 0.5, 1),
                  dist = "normal", stringsAsFactors = FALSE)
g4$n2 <- g4$n1
S4 <- runs(g4, "results_S4_null_borderline.csv")

# S5: large-sample intervals (k = 5, true maximal SSMD = 2, normal, balanced)
g5 <- expand.grid(n1 = c(20, 50, 200, 500), k = 5, sit = c("a", "b", "c"), theta = 2,
                  dist = "normal", stringsAsFactors = FALSE)
g5$n2 <- g5$n1
S5 <- runs(g5, "results_S5_largesample.csv")

# ---- S6: fixed direction (noncentral-t intervals and unbiased estimators) ------------------
Kfac <- function(nu) sqrt(2 / nu) * exp(lgamma(nu / 2) - lgamma((nu - 1) / 2))
nct_ci <- function(Tobs, df) {           # delta_L, delta_U by inverting the noncentral-t cdf
  f <- function(dl, p) pt(Tobs, df, ncp = dl) - p
  w <- 10 + abs(Tobs) * 3
  c(uniroot(f, c(Tobs - w, Tobs + w), p = 1 - alpha / 2, tol = 1e-9)$root,
    uniroot(f, c(Tobs - w, Tobs + w), p = alpha / 2, tol = 1e-9)$root)
}
fixed_rep <- function(sit, n1, n2, ssmd, sdr) {
  if (sit == "a") {
    x1 <- rnorm(n1, ssmd * sqrt(2), 1); x2 <- rnorm(n2, 0, 1)
    nu <- n1 + n2 - 2; sp <- sqrt(((n1 - 1) * var(x1) + (n2 - 1) * var(x2)) / nu)
    ba <- sqrt(2 * n1 * n2 / (n1 + n2)); Tt <- (mean(x1) - mean(x2)) / (sp * sqrt(1 / n1 + 1 / n2))
    est <- Kfac(nu) / ba * Tt; ci <- nct_ci(Tt, nu) / ba
  } else if (sit == "c") {
    d <- rnorm(n1, ssmd, 1); nu <- n1 - 1
    Tt <- sqrt(n1) * mean(d) / sd(d); est <- Kfac(nu) / sqrt(n1) * Tt; ci <- nct_ci(Tt, nu) / sqrt(n1)
  } else {
    s1 <- 1; s2 <- sdr; x1 <- rnorm(n1, ssmd * sqrt(s1^2 + s2^2), s1); x2 <- rnorm(n2, 0, s2)
    v1 <- var(x1); v2 <- var(x2)
    nuW <- (v1 / n1 + v2 / n2)^2 / (v1^2 / (n1^2 * (n1 - 1)) + v2^2 / (n2^2 * (n2 - 1)))
    nueff <- (v1 + v2)^2 / (v1^2 / (n1 - 1) + v2^2 / (n2 - 1))
    TW <- (mean(x1) - mean(x2)) / sqrt(v1 / n1 + v2 / n2)
    cn <- sqrt((v1 / n1 + v2 / n2) / (v1 + v2))
    est <- Kfac(nueff) * (mean(x1) - mean(x2)) / sqrt(v1 + v2)
    ci <- nct_ci(TW, nuW) * cn
  }
  c(est = est, lo = ci[1], hi = ci[2])
}
g6 <- data.frame(sit = c("a", "c", "b", "b", "b"), n1 = c(8, 10, 10, 8, 20), n2 = c(15, 10, 10, 20, 8),
                 ssmd = c(1, 0.8, 1, 1, 1), sdr = c(1, 1, 2, 2, 2), stringsAsFactors = FALSE)
S6 <- do.call(rbind, lapply(seq_len(nrow(g6)), function(i) with(g6[i, ], {
  r <- do.call(rbind, mclapply(1:2000, function(j) fixed_rep(sit, n1, n2, ssmd, sdr),
                               mc.cores = NCORE, mc.set.seed = TRUE))
  data.frame(sit, n1, n2, ssmd, sd_ratio = sdr, est_mean = mean(r[, "est"]),
             coverage = mean(r[, "lo"] <= ssmd & ssmd <= r[, "hi"]))
})))
write.csv(S6, "results_S6_fixed_direction.csv", row.names = FALSE)

options(width = 200)
for (nm in c("S2", "S3", "S4", "S5", "S6")) { cat("\n==", nm, "==\n"); print(get(nm), digits = 3) }
cat("R_REP =", R_REP, "\n")
