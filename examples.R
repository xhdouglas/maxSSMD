# Simulated illustrative examples for the revised maxSSMD manuscript (no real screening data).
# Example 1: plate-level quality control, situation (b): 6 positive-control and 18 negative-control
#            wells on one plate, two readouts (A: log2 reporter intensity; B: log2 cell count).
# Example 2: hit selection, situation (c): three siRNAs on six replicate plates, each paired with
#            the median of the negative-control wells on its own plate.
# Every number reported in the manuscript is recomputed here from the rounded data in the tables.
suppressMessages(library(MASS))
alpha <- 0.05
tr <- function(M) sum(diag(M))
ncp_ci <- function(Fobs, df1, df2) {
  f <- function(l, p) pf(Fobs, df1, df2, ncp = l) - p
  hi_lim <- 10; while (pf(Fobs, df1, df2, ncp = hi_lim) > alpha / 2) hi_lim <- hi_lim * 2
  lo <- if (pf(Fobs, df1, df2, ncp = 0) <= 1 - alpha / 2) 0 else uniroot(f, c(0, hi_lim), p = 1 - alpha / 2, tol = 1e-10)$root
  hi <- if (pf(Fobs, df1, df2, ncp = 0) <= alpha / 2) 0 else uniroot(f, c(0, hi_lim), p = alpha / 2, tol = 1e-10)$root
  c(lo, hi)
}
cmat <- function(s, r) diag(s) %*% matrix(c(1, r, r, 1), 2) %*% diag(s)

# ------------------------------- Example 1 -----------------------------------------------
pick1 <- function(seed) {
  set.seed(seed)
  neg <- round(mvrnorm(18, c(10, 9), cmat(c(.30, .30), .9)), 2)
  pos <- round(mvrnorm(6, c(9.2, 8.9), cmat(c(.33, .33), .9)), 2)
  list(pos = pos, neg = neg)
}
ex1 <- function(d) {
  P <- d$pos; N <- d$neg; n1 <- nrow(P); n2 <- nrow(N); k <- 2
  m <- colMeans(P) - colMeans(N); S1 <- cov(P); S2 <- cov(N); Ss <- S1 + S2
  single <- m / sqrt(diag(Ss))
  b <- solve(Ss, m)
  th2 <- drop(t(m) %*% b); th <- -sqrt(th2)          # oriented: positive control below negative control
  A1 <- S1 / n1; A2 <- S2 / n2; Se <- A1 + A2
  T2 <- drop(t(m) %*% solve(Se, m))
  nuNM <- (tr(Se %*% Se) + tr(Se)^2) / ((tr(A1 %*% A1) + tr(A1)^2) / (n1 - 1) + (tr(A2 %*% A2) + tr(A2)^2) / (n2 - 1))
  Fobs <- (nuNM - k + 1) / (k * nuNM) * T2
  lam <- ncp_ci(Fobs, k, nuNM - k + 1)
  ci <- -rev(sqrt(lam * th2 / T2))
  list(m = m, S1 = S1, S2 = S2, Ss = Ss, single = single, beta = b, beta_unit = b / sqrt(sum(b^2)),
       ratio = b[2] / b[1], th = th, T2 = T2, nuNM = nuNM, Fobs = Fobs, lam = lam, ci = ci,
       auroc = pnorm(-th), auroc_single = pnorm(-single), means = rbind(pos = colMeans(P), neg = colMeans(N)))
}
# choose a seed whose estimates are typical (plug-in close to its expected inflation, singles close to truth)
score1 <- sapply(1:400, function(s) { r <- ex1(pick1(s)); abs(r$th + 3.9) + abs(r$single[1] + 1.8) + abs(r$single[2] + 0.25) })
s1 <- which.min(score1); d1 <- pick1(s1); r1 <- ex1(d1)

# ------------------------------- Example 2 -----------------------------------------------
plate_eff <- c(0.45, -0.30, 0.15, -0.55, 0.25, 0.00)
pick2 <- function(seed) {
  set.seed(seed)
  negmed <- round(cbind(10 + plate_eff + rnorm(6, 0, .05), 9 + plate_eff + rnorm(6, 0, .05)), 2)
  Sd <- cmat(c(.25, .25), .9)
  eff <- list(c(-0.50, -0.05), c(-0.50, -0.50), c(0, 0))
  raw <- lapply(eff, function(e) round(negmed + mvrnorm(6, e, Sd), 2))
  list(negmed = negmed, raw = raw)
}
ex2one <- function(D) {                   # D: 6 x 2 paired differences
  n <- nrow(D); k <- 2; nu <- n - 1
  d <- colMeans(D); S <- cov(D)
  single <- d / sqrt(diag(S))
  b <- solve(S, d); D2 <- drop(t(d) %*% b)
  D2u <- (nu - k - 1) / nu * D2 - k / n
  T2 <- n * D2; Fobs <- (n - k) / (k * (n - 1)) * T2
  lam <- ncp_ci(Fobs, k, n - k)
  sgn <- if (d[1] < 0) -1 else 1             # orient by the change in readout A
  list(d = d, S = S, single = single, beta = sgn * b, beta_unit = sgn * b / sqrt(sum(b^2)),
       th = sgn * sqrt(D2), bc = sgn * sqrt(max(D2u, 0)), T2 = T2, Fobs = Fobs, lam = lam,
       ci = sort(sgn * sqrt(lam / n)), auroc = pnorm(sqrt(D2)))
}
ex2 <- function(d) lapply(d$raw, function(R) ex2one(R - d$negmed))
score2 <- sapply(1:400, function(s) { r <- ex2(pick2(s))
  abs(r[[1]]$single[1] + 2) + abs(r[[1]]$th + 5) + abs(r[[2]]$single[1] + 2) + abs(r[[2]]$single[2] + 2) +
  abs(r[[3]]$single[1]) + abs(r[[3]]$single[2]) })
s2 <- which.min(score2); d2 <- pick2(s2); r2 <- ex2(d2)

# ------------------------------- output --------------------------------------------------
options(width = 160)
cat("Example 1 seed", s1, "\n"); print(data.frame(group = c(rep("positive", 6), rep("negative", 18)), rbind(d1$pos, d1$neg)))
str(r1, digits.d = 6)
cat("\nscore weights for A - c*B: c =", -r1$ratio, "\n")
cat("\nExample 2 seed", s2, "\n")
print(cbind(plate = 1:6, negmed = d2$negmed, s1 = d2$raw[[1]], s2 = d2$raw[[2]], s3 = d2$raw[[3]]))
for (i in 1:3) { cat("\n-- siRNA", i, " differences:\n"); print(round(d2$raw[[i]] - d2$negmed, 2)); str(r2[[i]], digits.d = 6) }
saveRDS(list(d1 = d1, r1 = r1, d2 = d2, r2 = r2), "examples.rds")

# ---- Example 1: Krishnamoorthy-Yu interval and single-readout intervals; Example 2: fixed score L = A - 0.85 B ----
e <- readRDS("examples.rds"); alpha <- 0.05; tr <- function(M) sum(diag(M))
ncp_ci <- function(Fobs, df1, df2) { f <- function(l, p) pf(Fobs, df1, df2, ncp = l) - p
  hi_lim <- 10; while (pf(Fobs, df1, df2, ncp = hi_lim) > alpha / 2) hi_lim <- hi_lim * 2
  lo <- if (pf(Fobs, df1, df2, ncp = 0) <= 1 - alpha / 2) 0 else uniroot(f, c(0, hi_lim), p = 1 - alpha / 2, tol = 1e-10)$root
  hi <- uniroot(f, c(0, hi_lim), p = alpha / 2, tol = 1e-10)$root; c(lo, hi) }
P <- e$d1$pos; N <- e$d1$neg; n1 <- 6; n2 <- 18; k <- 2
m <- colMeans(P) - colMeans(N); A1 <- cov(P)/n1; A2 <- cov(N)/n2; Se <- A1 + A2; Ss <- cov(P) + cov(N)
th2 <- drop(t(m) %*% solve(Ss, m)); T2 <- drop(t(m) %*% solve(Se, m))
Si <- solve(Se); B1 <- A1 %*% Si; B2 <- A2 %*% Si
nuKY <- (k + k^2) / ((tr(B1 %*% B1) + tr(B1)^2) / (n1 - 1) + (tr(B2 %*% B2) + tr(B2)^2) / (n2 - 1))
Fk <- (nuKY - k + 1) / (k * nuKY) * T2; lam <- ncp_ci(Fk, k, nuKY - k + 1)
cat("m", m, "\nSs", Ss, "\nSe", Se, "\nth2", th2, "th", sqrt(th2), "T2", T2, "ratio th2/T2", th2/T2, "\nnuKY", nuKY, "F", Fk, "df2", nuKY-k+1, "lam", lam, "CI", -rev(sqrt(lam*th2/T2)), "\n")
cat("rho", Ss[1,2]/sqrt(Ss[1,1]*Ss[2,2]), "\n")
# Example 2 details for the tables
for (i in 1:3) { r <- e$r2[[i]]; cat("siRNA",i,"d",r$d,"S",r$S,"rho",r$S[1,2]/sqrt(r$S[1,1]*r$S[2,2]),"T2",r$T2,"F",r$Fobs,"lam",r$lam,"\n") }

nct_ci <- function(Tobs, df) { f <- function(dl, p) pt(Tobs, df, ncp = dl) - p; w <- 10 + abs(Tobs) * 3
  c(uniroot(f, c(Tobs - w, Tobs + w), p = 1 - alpha / 2, tol = 1e-10)$root, uniroot(f, c(Tobs - w, Tobs + w), p = alpha / 2, tol = 1e-10)$root) }
P <- e$d1$pos; N <- e$d1$neg; n1 <- 6; n2 <- 18
for (j in 1:2) { x1 <- P[, j]; x2 <- N[, j]; v1 <- var(x1); v2 <- var(x2)
  mm <- (mean(x1) - mean(x2)) / sqrt(v1 + v2)
  nuW <- (v1/n1 + v2/n2)^2 / (v1^2/(n1^2*(n1-1)) + v2^2/(n2^2*(n2-1)))
  TW <- (mean(x1) - mean(x2)) / sqrt(v1/n1 + v2/n2); cn <- sqrt((v1/n1 + v2/n2)/(v1 + v2))
  ci <- nct_ci(TW, nuW) * cn
  cat(sprintf("readout %d: MM %.3f  nuW %.2f  CI (%.3f, %.3f) AUROC %.3f\n", j, mm, nuW, ci[1], ci[2], pnorm(abs(mm)))) }

Kfac <- function(nu) sqrt(2 / nu) * exp(lgamma(nu / 2) - lgamma((nu - 1) / 2))
nct_ci <- function(Tobs, df) { f <- function(dl, p) pt(Tobs, df, ncp = dl) - p; w <- 10 + abs(Tobs) * 3
  c(uniroot(f, c(Tobs - w, Tobs + w), p = 1 - alpha / 2, tol = 1e-10)$root, uniroot(f, c(Tobs - w, Tobs + w), p = alpha / 2, tol = 1e-10)$root) }
cc <- 0.85    # score L = A - 0.85 B, the direction found in Example 1 (rounded)
for (i in 1:3) {
  D <- e$d2$raw[[i]] - e$d2$negmed
  dl <- round(D[, 1] - cc * D[, 2], 4); n <- length(dl); nu <- n - 1
  Tt <- sqrt(n) * mean(dl) / sd(dl)
  cat(sprintf("siRNA %d: dL = %s\n  mean %.4f sd %.4f  MM SSMD %.3f  UMVUE %.3f  K=%.4f  T=%.3f  CI (%.3f, %.3f)  AUROC %.3f\n",
    i, paste(sprintf("%.3f", dl), collapse = " "), mean(dl), sd(dl), mean(dl) / sd(dl), Kfac(nu) * mean(dl) / sd(dl), Kfac(nu), Tt,
    nct_ci(Tt, nu)[1] / sqrt(n), nct_ci(Tt, nu)[2] / sqrt(n), pnorm(abs(Kfac(nu) * mean(dl) / sd(dl)))))
  # single-readout paired UMVUE and intervals for comparison
  for (j in 1:2) { x <- D[, j]; Tj <- sqrt(n) * mean(x) / sd(x)
    cat(sprintf("   readout %s: UMVUE %.3f CI (%.3f, %.3f)\n", c("A","B")[j], Kfac(nu)*mean(x)/sd(x), nct_ci(Tj, nu)[1]/sqrt(n), nct_ci(Tj, nu)[2]/sqrt(n))) }
}
# Example 1 single-readout and score-level checks
P <- e$d1$pos; N <- e$d1$neg
for (j in 1:2) cat("Ex1 readout", j, "pos mean", mean(P[, j]), "neg mean", mean(N[, j]), "pos var", var(P[, j]), "neg var", var(N[, j]), "\n")
LP <- P[, 1] - cc * P[, 2]; LN <- N[, 1] - cc * N[, 2]
cat("Ex1 score A-0.85B: pos mean", mean(LP), "neg mean", mean(LN), "SSMD", (mean(LP) - mean(LN)) / sqrt(var(LP) + var(LN)), "\n")
cat("Ex1 cov pos", cov(P)[1,2], " cov neg", cov(N)[1,2], " cor pos", cor(P)[1,2], " cor neg", cor(N)[1,2], "\n")
