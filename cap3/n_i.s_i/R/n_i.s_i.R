###############################################################################
##  n_i.s_i.R  --  Chapter 3, heterogeneous saving rates s_i and birth rates n^L_i together
##
##  Same economy as baseline.R (same seed, same A_i(0), H_i(0), K_i(0), L_i(0)).
##  s_i: log s_i ~ N(log 0.20, 0.20), taken right after the baseline draws.
##  n^L_i: log n^L_i ~ N(log 0.01, 0.20), taken after s_i. Here s_i, n^L_i and psi_i are independent.
##  n^H = g^L(t) (ass:common), so H_i(t) = H_i(0) L(t)/L(0) and eq:E2 holds.
##  Runs: g_A = 0 and g_A > 0 at the baseline phi_K = 0.02, phi_L = 0.20; for both g_A three other
##  draws of K_i(0), L_i(0) (uniqueness), phi_K in {0.01, 0.05} and phi_L in {0.10, 0.50}.
##
##  Equations used (labels of 02_the_model.tex):
##    dK_i = s_i Y_i - delta K_i + phiK alpha (Y_i - K_i Y/K)            (eq:kagg)
##    dL_i = n^L_i L_i          + phiL beta  (Y_i - L_i Y/L)            (eq:lagg)
##    s = sum_i (Y_i/Y) s_i,   g^L = sum_i pi^L_i n^L_i                  (eq:sbar, eq:glagg)
##  Results checked, g_A = 0 (a rest point):
##    pi^K_i, pi^L_i solve eq:sharesclosed and eq:sharesclosedL together, a fixed point
##    r_i  -> alpha (s+phiK alpha)/(s_i+phiK alpha) (delta+g^L)/s        (eq:reqclosed, g_BGP = 0, n = g^L)
##    wL_i -> beta Y/L - (n^L_i - g^L)/phiL                               (eq:wLeq)
##    Y/K  -> (delta+g^L)/s,   g^K -> g^L                                 (eq:YKeq, eq:E3)
##  Results checked, g_A > 0: the birth gaps fade (eq:bgplab), the shares go to eq:jointK, eq:jointL
##    with s_i (the shares with saving alone), r_i -> eq:reqclosed with n = g^L, wL_i/(beta Y/L) -> 1.
###############################################################################
library(deSolve)

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
fig_dir <- file.path(here, "..", "figures"); res_dir <- file.path(here, "..", "results")
source(file.path(here, "..", "..", "..", "grid.R"))      # fixed position of the regions, maps

## ---- parameters (baseline values) ----------------------------------------------
N <- 225; alpha <- 0.33; beta <- 0.33; gamma <- 1 - alpha - beta
delta <- 0.025; sd0 <- 0.40; sdA <- 0.20
Tmax <- 600; times <- 0:Tmax; TT <- length(times)
s_med <- 0.20; n_med <- 0.01; sdS <- 0.20; sdN <- 0.20
gA_grid <- c(0, 0.02)
phiK_ref <- 0.02; phiL_ref <- 0.20                        # baseline intensities

set.seed(42)                                   # same draws as baseline.R, then s_i, then n^L_i
A0 <- exp(rnorm(N, 0, sdA)); H0 <- exp(rnorm(N, 0, sd0))
K0 <- exp(rnorm(N, 0, sd0)); L0 <- exp(rnorm(N, 0, sd0))
s_i <- s_med * exp(rnorm(N, 0, sdS))
n_i <- n_med * exp(rnorm(N, 0, sdN))
stopifnot(s_i > 0, s_i < 1, n_i > 0)
psi0 <- A0 * H0^gamma; Lt0 <- sum(L0); nmax <- max(n_i)

## ---- model (baseline.R with vectors s and n^L) -----------------------------------------
lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }
simulate <- function(s, nL, gA, pK = phiK_ref, pL = phiL_ref, Kinit = K0, Linit = L0) {
  lL0 <- log(sum(Linit))
  rhs <- function(t, x, p) {
    lK <- x[1:N]; lL <- x[N + 1:N]; lLt <- lse(lL)
    lY <- log(A0) + gA * t + alpha * lK + beta * lL + gamma * (log(H0) + lLt - lL0)   # n^H = g^L(t)
    YK <- exp(lse(lY) - lse(lK)); YL <- exp(lse(lY) - lLt)
    list(c(s * exp(lY - lK) - delta + pK * alpha * (exp(lY - lK) - YK),   # eq:kagg / K_i
           nL + pL * beta * (exp(lY - lL) - YL)))                            # eq:lagg / L_i
  }
  sol <- ode(c(log(Kinit), log(Linit)), times, rhs, NULL, method = "lsoda", rtol = 1e-10, atol = 1e-12)
  stopifnot(nrow(sol) == TT)
  K <- t(exp(sol[, 1 + 1:N])); L <- t(exp(sol[, 1 + N + 1:N])); Lt <- colSums(L)
  A <- A0 * exp(outer(rep(gA, N), times)); H <- outer(H0, Lt / sum(Linit))
  Y <- A * K^alpha * L^beta * H^gamma; P <- L + H
  Kt <- colSums(K); Yt <- colSums(Y); sbar <- colSums(s * Y) / Yt          # eq:sbar
  list(K = K, L = L, Y = Y, Kt = Kt, Lt = Lt, Yt = Yt, YL = Yt / Lt, sbar = sbar,
       gL = colSums(nL * L) / Lt,                                            # eq:glagg
       r = alpha * Y / K, wL = beta * Y / L, y = Y / P,
       piK = sweep(K, 2, Kt, "/"), piL = sweep(L, 2, Lt, "/"),
       gK = sbar * Yt / Kt - delta)                                          # eq:gkagg
}

## ---- equilibrium ----------------------------------------------------------------------
cc <- function(pK) s_i + pK * alpha
sbar_of <- function(piK, piL) { w <- piK^alpha * piL^beta * psi0; sum(s_i * w) / sum(w) }        # eq:sbar, Y_i/Y
sharesK <- function(piL, pK) { w <- (cc(pK) * piL^beta * psi0)^(1 / (1 - alpha)); w / sum(w) }    # eq:sharesclosed
sharesL <- function(piK, piL, gL, YL, pL) { Psi <- sum(piK^alpha * piL^beta * psi0)                # eq:Psi
  w <- (piK^alpha * psi0 / (Psi - (n_i - gL) * Psi / (pL * beta * YL)))^(1 / (1 - beta)); w / sum(w) }  # eq:sharesclosedL
joint <- function(pK) { k <- (cc(pK)^(1 - beta) * psi0)^(1 / gamma); l <- (cc(pK)^alpha * psi0)^(1 / gamma)
  list(piK = k / sum(k), piL = l / sum(l)) }                                                       # eq:jointK, eq:jointL
## Y/L at a rest point with g_A = 0: eq:wLeqbgp divided by beta, with g_BGP = 0, n = g^L and s from eq:sbar.
## Psi/L^gamma = sum_i (pi^K_i)^alpha (pi^L_i)^beta A_i(0) (H_i(0)/L(0))^gamma, since H/L = H(0)/L(0)
YL_rest <- function(piK, piL, gL)
  ((sbar_of(piK, piL) / (delta + gL))^alpha * sum(piK^alpha * piL^beta * psi0) / Lt0^gamma)^(1 / (1 - alpha))
## Fixed point with g_A = 0. The unknown em is the right side of eq:exist over its left side for the region with the
## highest birth rate, so g^L = n_max - em phiL beta Y/L. For a given em, eq:sharesclosed, eq:sharesclosedL and
## Y/L are iterated together; em is then fixed by eq:glagg, h = 0. Both share equations are normalised to sum to
## one: with eq:glagg this gives eq:E1c exactly (multiply eq:E1c by pi^L_i and sum over i)
at_em <- function(em, pK, pL) {
  piL <- joint(pK)$piL; yl <- YL_rest(joint(pK)$piK, piL, mean(n_i))
  for (it in 1:10000) {
    gL <- nmax - em * pL * beta * yl
    piK <- sharesK(piL, pK); piLn <- sharesL(piK, piL, gL, yl, pL); yn <- YL_rest(piK, piLn, gL)
    done <- max(abs(log(piLn / piL))) < 1e-13 && abs(yn / yl - 1) < 1e-14
    piL <- piLn; yl <- (yl + yn) / 2
    if (done) break
  }
  list(piK = sharesK(piL, pK), piL = piL, gL = gL, YL = yl, h = sum(piL * n_i) - gL)
}
fixed_point <- function(pK, pL) {
  f <- function(em) at_em(em, pK, pL)$h
  j <- joint(pK); hi <- min(1 - 1e-12, (nmax - min(n_i)) / (pL * beta * YL_rest(j$piK, j$piL, mean(n_i))))
  stopifnot(f(0) < 0, f(hi) > 0)
  e <- at_em(uniroot(f, c(0, hi), tol = 1e-13 * hi)$root, pK, pL); stopifnot(abs(e$h) < 1e-12)
  e
}
equil <- function(gA, pK = phiK_ref, pL = phiL_ref) {
  e <- if (gA == 0) fixed_point(pK, pL) else { j <- joint(pK); c(j, list(gL = sum(j$piL * n_i), YL = Inf)) }  # eq:bgplab
  e$s <- sbar_of(e$piK, e$piL); e$g <- gA / (1 - alpha) + e$gL; e$YK <- (delta + e$g) / e$s   # eq:E3, eq:YKeq
  e$r <- alpha * (e$s + pK * alpha) / cc(pK) * (delta + e$g) / e$s                               # eq:reqclosed
  e$wLrel <- 1 - (n_i - e$gL) / (pL * beta * e$YL)                                               # eq:wLeq / (beta Y/L)
  e
}
dist_eq <- function(pi_sim, pi_star) apply(abs(log(sweep(pi_sim, 1, pi_star, "/"))), 2, max)
half_life <- function(d) which(d <= d[1] / 2)[1] - 1
sdl <- function(M) apply(log(M), 2, sd)

## ---- runs ---------------------------------------------------------------------------
cases <- data.frame(phiK = c(phiK_ref, 0.01, 0.05, phiK_ref, phiK_ref), phiL = c(phiL_ref, phiL_ref, phiL_ref, 0.10, 0.50))
grid <- data.frame(cases[rep(1:5, 2), ], gA = rep(gA_grid, each = 5), row.names = NULL)
runs <- lapply(seq_len(nrow(grid)), function(k) simulate(s_i, n_i, grid$gA[k], grid$phiK[k], grid$phiL[k]))
eqs  <- lapply(seq_len(nrow(grid)), function(k) equil(grid$gA[k], grid$phiK[k], grid$phiL[k]))
id <- function(gA, pK = phiK_ref, pL = phiL_ref) which(grid$gA == gA & grid$phiK == pK & grid$phiL == pL)
ks <- sapply(gA_grid, id)                                   # the two runs at the baseline intensities

## uniqueness: other draws of K_i(0), L_i(0), as in baseline.R. L(0) is rescaled to the baseline total:
## with g_A = 0 the rest point depends on H/L = H(0)/L(0), which must stay the same data
draws_g <- lapply(gA_grid, function(g) lapply(1:3, function(k) { set.seed(100 + k)
  Kd <- exp(rnorm(N, 0, sd0)); Ld <- exp(rnorm(N, 0, sd0))
  simulate(s_i, n_i, g, Kinit = Kd, Linit = Ld * Lt0 / sum(Ld)) }))

## regression of the simulated log shares on log(s_i + phiK alpha) and log psi_i
slopes <- function(pi_T, pK) unname(coef(lm(log(pi_T) ~ log(cc(pK)) + log(psi0)))[2:3])
tab <- do.call(rbind, lapply(seq_len(nrow(grid)), function(k) { x <- runs[[k]]; e <- eqs[[k]]; p <- grid$phiL[k]
  bK <- slopes(x$piK[, TT], grid$phiK[k]); bL <- slopes(x$piL[, TT], grid$phiK[k])
  data.frame(gA = grid$gA[k], phiK = grid$phiK[k], phiL = p,
             s_T = x$sbar[TT], s_eq = e$s, gL_T = x$gL[TT], gL_eq = e$gL, gK_T = x$gK[TT], gK_eq = e$g,
             YK_T = x$Yt[TT] / x$Kt[TT], YK_eq = e$YK,
             err_r = max(abs(x$r[, TT] / e$r - 1)),
             err_wgap = max(abs(p * (x$wL[, TT] - beta * x$YL[TT]) + (n_i - x$gL[TT]))) / max(abs(n_i - x$gL[TT])),
             dist_piK = dist_eq(x$piK, e$piK)[TT], dist_piL = dist_eq(x$piL, e$piL)[TT],
             half_life_piK = half_life(dist_eq(x$piK, e$piK)), half_life_piL = half_life(dist_eq(x$piL, e$piL)),
             sd_log_r_T = sd(log(x$r[, TT])), sd_log_r_eq = sd(log(e$r)),
             sd_log_wL_T = sdl(x$wL)[TT], sd_log_wL_eq = sd(log(e$wLrel)),
             sd_log_piL_T = sd(log(x$piL[, TT])),
             bYL_eq = beta * e$YL, gapmax_eq = (nmax - e$gL) / p,               # the two sides of eq:exist
             ## eq:sharesclosed and eq:sharesclosedL with the simulated values at T
             err_shK = max(abs(log(x$piK[, TT] / sharesK(x$piL[, TT], grid$phiK[k])))),
             err_shL = max(abs(log(x$piL[, TT] / sharesL(x$piK[, TT], x$piL[, TT], x$gL[TT], x$YL[TT], p)))),
             slope_piK_s = bK[1], slope_piK_psi = bK[2], slope_piL_s = bL[1], slope_piL_psi = bL[2]) }))
b <- runs[[ks[1]]]; eb <- eqs[[ks[1]]]                     # reference run for the path figures: g_A = 0

## ---- figures ----------------------------------------------------------------------
acol <- c("#d1495b", "#1b6ca8")                            # g_A = 0 red, g_A > 0 blue
dcol <- c("black", "#1b6ca8", "#d1495b", "#2a9d8f")
samp <- sort(sample(N, 40))                                # the same forty regions as in baseline.R
scol <- hcl.colors(100, "viridis")[ceiling(100 * rank(n_i)[samp] / N)]
mp <- function(M, main, ...) matplot(times, t(M[samp, ]), type = "l", lty = 1, lwd = .7,
                                     col = scol, xlab = "t", ylab = "", main = main, ...)
glab <- function(gA) if (gA == 0) "g_A = 0" else paste("g_A =", gA)
fig <- function(name, w, h) png(file.path(fig_dir, name), w, h, res = 120)

fig("initial_distributions.png", 2000, 500); par(mfrow = c(1, 4), mar = c(4, 4.2, 3, 1))
hist(s_i, breaks = 20, freq = FALSE, col = "#9ebcda", border = "white", main = "s_i", xlab = "", ylab = "density")
hist(n_i, breaks = 20, freq = FALSE, col = "#9ebcda", border = "white", main = "n^L_i", xlab = "", ylab = "density")
plot(s_i, n_i, pch = 19, cex = .5, xlab = "s_i", ylab = "n^L_i", main = sprintf("s_i and n^L_i: correlation %.3f", cor(s_i, n_i)))
plot(N * b$piL[, 1], N * eb$piL, pch = 19, cex = .5, log = "xy", col = "#1b6ca8",
     xlab = "N pi^L_i(0)", ylab = "N pi^L_i, equilibrium", main = sprintf("start and equilibrium, phi_L = %.2f, g_A = 0", phiL_ref))
abline(0, 1, lty = 2)
invisible(dev.off())

## baseline panels (g^K, Y/K, dispersion of prices) plus the two endogenous averages s and g^L
agg <- list(list("g^K", function(x) x$gK, function(e) e$g), list("Y/K", function(x) x$Yt / x$Kt, function(e) e$YK),
            list("aggregate saving rate s", function(x) x$sbar, function(e) e$s),
            list("aggregate growth of labour g^L", function(x) x$gL, function(e) e$gL),
            list("sd of log r_i", function(x) sdl(x$r), function(e) sd(log(e$r))),
            list("sd of log wL_i", function(x) sdl(x$wL), function(e) sd(log(e$wLrel))))
fig("aggregates.png", 1500, 1000); par(mfrow = c(2, 3), mar = c(4, 4.2, 3, 1))
for (a in agg) {
  plot(NA, xlim = c(0, Tmax), ylim = range(sapply(ks, function(k) a[[2]](runs[[k]]))), xlab = "t", ylab = "", main = a[[1]])
  for (j in 1:2) { lines(times, a[[2]](runs[[ks[j]]]), lwd = 2, col = acol[j]); abline(h = a[[3]](eqs[[ks[j]]]), lty = 2, col = acol[j]) } }
legend("topright", legend = sapply(gA_grid, glab), col = acol, lwd = 2, bty = "n")
invisible(dev.off())

wLeq_t <- function(x) sweep(-outer(n_i, x$gL, "-") / phiL_ref, 2, beta * x$YL, "+")   # eq:wLeq at each date
fig("prices.png", 2000, 1000); par(mfrow = c(2, 4), mar = c(4, 4.2, 3, 1))
for (j in 1:2) { x <- runs[[ks[j]]]; e <- eqs[[ks[j]]]
  mp(x$r, paste0("r_i, ", glab(gA_grid[j])), log = "y")
  mp(x$r / e$r, paste0("r_i / r_i^EQ, ", glab(gA_grid[j])), log = "y"); abline(h = 1, lty = 2, col = "red", lwd = 2)
  mp(x$wL, paste0("wL_i, ", glab(gA_grid[j])), log = "y")
  mp(x$wL / wLeq_t(x), paste0("wL_i / wL_i^EQ, ", glab(gA_grid[j]))); abline(h = 1, lty = 2, col = "red", lwd = 2) }
invisible(dev.off())

fig("shares.png", 1500, 500); par(mfrow = c(1, 3), mar = c(4, 4.2, 3, 1))
mp(b$piK, "pi^K_i, g_A = 0", log = "y"); mp(b$piL, "pi^L_i, g_A = 0", log = "y")
plot(eb$piK, b$piK[, TT], pch = 19, cex = .5, col = "#1b6ca8", log = "xy",
     xlab = "equilibrium shares", ylab = "simulated shares at T", main = "pi^K_i (dots), pi^L_i (crosses)")
points(eb$piL, b$piL[, TT], pch = 4, cex = .6, col = "#d1495b"); abline(0, 1, lty = 2)
invisible(dev.off())

## distribution of the shares over all N regions, t = 0 against T, as in baseline.R; dashed line at the mean share 1/N
hd <- function(v0, vT, main) { br <- seq(0, 1.001 * max(v0, vT), length.out = 41)
  h0 <- hist(v0, br, plot = FALSE); hT <- hist(vT, br, plot = FALSE); d0 <- density(v0, from = 0); dT <- density(vT, from = 0)
  plot(h0, freq = FALSE, col = adjustcolor("#9ecae1", .6), border = "white", main = main, xlab = "", ylab = "density",
       ylim = c(0, max(h0$density, hT$density, d0$y, dT$y)))
  plot(hT, freq = FALSE, col = adjustcolor("#d1495b", .45), border = "white", add = TRUE)
  lines(d0, lwd = 2, col = "#1b6ca8"); lines(dT, lwd = 2, col = "#7a1f2b"); abline(v = 1 / N, lty = 2)
  legend("topright", c("t = 0", "T"), fill = c(adjustcolor("#9ecae1", .6), adjustcolor("#d1495b", .45)), border = "white", bty = "n") }
fig("shares_dist.png", 1500, 500); par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
hd(b$piK[, 1], b$piK[, TT], "pi^K_i, g_A = 0"); hd(b$piL[, 1], b$piL[, TT], "pi^L_i, g_A = 0")
invisible(dev.off())

## the two causes: shares at T against eq:jointK, eq:jointL (saving only), and the
## gap in logs from them against the birth gap n^L_i - g^L of eq:wLeq and eq:sharesclosedL
fig("shares_sn.png", 1500, 600); par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1)); jt <- joint(phiK_ref)
gapL <- lapply(ks, function(k) log(runs[[k]]$piL[, TT] / jt$piL)); gapK <- lapply(ks, function(k) log(runs[[k]]$piK[, TT] / jt$piK))
plot(jt$piL, runs[[ks[1]]]$piL[, TT], pch = 19, cex = .5, col = acol[1], log = "xy",
     xlab = "pi^L_i, eq:jointL", ylab = "simulated pi^L_i (T)", main = "labour shares against eq:jointL")
points(jt$piL, runs[[ks[2]]]$piL[, TT], pch = 4, cex = .6, col = acol[2]); abline(0, 1, lty = 2)
legend("topleft", legend = sapply(gA_grid, glab), col = acol, pch = c(19, 4), bty = "n")
plot(NA, xlim = range(sapply(ks, function(k) n_i - runs[[k]]$gL[TT])), ylim = range(gapL, gapK), xlab = "n^L_i - g^L (T)",
     ylab = "log pi_i (T) - log pi_i (eq:jointK, eq:jointL)", main = "labour (dots) and capital (crosses)")
for (j in 1:2) { gb <- n_i - runs[[ks[j]]]$gL[TT]
  points(gb, gapL[[j]], pch = 19, cex = .5, col = acol[j]); points(gb, gapK[[j]], pch = 4, cex = .6, col = acol[j]) }
abline(h = 0, v = 0, lty = 3)
invisible(dev.off())

fig("convergence.png", 1500, 500); par(mfrow = c(1, 3), mar = c(4, 4.2, 3, 1))
mp(b$y, "y_i (g_A = 0, no trend)", log = "y")
g <- (log(b$y[, TT]) - log(b$y[, 1])) / Tmax; fitg <- lm(g ~ log(b$y[, 1]))
plot(log(b$y[, 1]), g, pch = 19, cex = .5, xlab = "log y_i(0)", ylab = "mean growth of y_i",
     main = sprintf("beta-convergence: slope %.4f", coef(fitg)[2])); abline(fitg, col = "red", lwd = 2)
plot(NA, xlim = c(0, Tmax), ylim = range(sapply(ks, function(k) sdl(runs[[k]]$y))), xlab = "t", ylab = "sd of log y_i",
     main = "sigma-convergence")
for (j in 1:2) lines(times, sdl(runs[[ks[j]]]$y), lwd = 2, col = acol[j])
legend("bottomright", legend = sapply(gA_grid, glab), col = acol, lwd = 2, bty = "n")
invisible(dev.off())

fig("uniqueness.png", 1500, 500); par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
plot(times, dist_eq(b$piK, eb$piK), type = "l", lwd = 2, log = "y", xlab = "t",
     ylab = "distance from equilibrium", main = "4 initial draws, g_A = 0")
for (k in 1:3) lines(times, dist_eq(draws_g[[1]][[k]]$piK, eb$piK), lwd = 2, col = dcol[k + 1])
plot(eb$piK, b$piK[, TT], pch = 19, cex = .5, log = "xy", xlab = "equilibrium pi^K_i", ylab = "simulated pi^K_i (T)",
     main = "4 initial draws, g_A = 0")
for (k in 1:3) points(eb$piK, draws_g[[1]][[k]]$piK[, TT], pch = 19, cex = .5, col = dcol[k + 1]); abline(0, 1, lty = 2)
invisible(dev.off())

## same layout as baseline.R: capital shares by phi_K, labour shares by phi_L, each against its own equilibrium
fig("mobility.png", 1500, 500); par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
pKs <- c(0.01, 0.02, 0.05); pLs <- c(0.10, 0.20, 0.50)
plot(NA, xlim = c(0, 300), ylim = c(1e-6, 5), log = "y", xlab = "t", ylab = "distance from equilibrium", main = "capital shares, g_A = 0")
for (m in 1:3) { k <- id(0, pK = pKs[m]); lines(times, dist_eq(runs[[k]]$piK, eqs[[k]]$piK), lwd = 2, col = dcol[m]) }
legend("topright", legend = paste("phi_K =", pKs), col = dcol[1:3], lwd = 2, bty = "n")
plot(NA, xlim = c(0, 300), ylim = c(1e-6, 5), log = "y", xlab = "t", ylab = "distance from equilibrium", main = "labour shares, g_A = 0")
for (m in 1:3) { k <- id(0, pL = pLs[m]); lines(times, dist_eq(runs[[k]]$piL, eqs[[k]]$piL), lwd = 2, col = dcol[m]) }
legend("topright", legend = paste("phi_L =", pLs), col = dcol[1:3], lwd = 2, bty = "n")
invisible(dev.off())

## maps of the shares on the fixed grid of grid.R: t = 0 against T, with g_A = 0 (top) and g_A = 0.02
## (bottom). The position plays no role in the model, so the map at T is a patchwork in both cases.
## Same grid and colour scale as the maps of Chapter 5.
z0 <- runs[[ks[1]]]; z2 <- runs[[ks[2]]]
share_map(file.path(fig_dir, "map.png"), h = 1000, lay = matrix(c(0, 1, 1, 0, 2, 2, 4, 4, 3, 3, 5, 5, 6, 6, 6, 6), 4), widths = c(1, 1, 1, 0.25),
          list("pi^K_i(0)" = z0$piK[, 1], "pi^K_i(T), g_A = 0" = z0$piK[, TT], "pi^L_i(T), g_A = 0" = z0$piL[, TT],
               "pi^K_i(T), g_A = 0.02" = z2$piK[, TT], "pi^L_i(T), g_A = 0.02" = z2$piL[, TT]))

## ---- results ------------------------------------------------------------------------
write.csv(tab, file.path(res_dir, "summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(ks, function(k) { x <- runs[[k]]; e <- eqs[[k]]
  data.frame(gA = grid$gA[k], t = times, K = x$Kt, L = x$Lt, Y = x$Yt, YK = x$Yt / x$Kt, gK = x$gK, gL = x$gL, s = x$sbar,
             sd_log_r = sdl(x$r), sd_log_wL = sdl(x$wL), sd_log_y = sdl(x$y),
             dist_piK = dist_eq(x$piK, e$piK), dist_piL = dist_eq(x$piL, e$piL)) })),
  file.path(res_dir, "aggregates.csv"), row.names = FALSE)
cs <- data.frame(i = 1:N, s_i = s_i, n_i = n_i, A0 = A0, H0 = H0, K0 = K0, L0 = L0, psi0 = psi0)
for (k in ks) { tag <- paste0("gA", grid$gA[k])
  cs[[paste0("r_T_", tag)]] <- runs[[k]]$r[, TT];     cs[[paste0("r_eq_", tag)]] <- eqs[[k]]$r
  cs[[paste0("wL_T_", tag)]] <- runs[[k]]$wL[, TT];   cs[[paste0("wLrel_eq_", tag)]] <- eqs[[k]]$wLrel
  cs[[paste0("piK_T_", tag)]] <- runs[[k]]$piK[, TT]; cs[[paste0("piK_eq_", tag)]] <- eqs[[k]]$piK
  cs[[paste0("piL_T_", tag)]] <- runs[[k]]$piL[, TT]; cs[[paste0("piL_eq_", tag)]] <- eqs[[k]]$piL }
write.csv(cs, file.path(res_dir, "cross_section.csv"), row.names = FALSE)

sink(file.path(res_dir, "summary.txt"))
cat("draws: s_i range", range(s_i), "; n^L_i range", range(n_i), "; cor(s_i, n^L_i)", cor(s_i, n_i),
    "; cor(s_i, log psi_i)", cor(s_i, log(psi0)), "; cor(n^L_i, log psi_i)", cor(n_i, log(psi0)), "\n")

cat("\n== Aggregates, factor prices and distribution at T, baseline intensities\n")
print(tab[ks, c("gA", "s_T", "s_eq", "gL_T", "gL_eq", "gK_T", "gK_eq", "YK_T", "YK_eq")], digits = 6, row.names = FALSE)
print(tab[ks, c("gA", "err_r", "err_wgap", "dist_piK", "dist_piL", "sd_log_r_T", "sd_log_r_eq", "sd_log_wL_T", "sd_log_wL_eq")],
      digits = 4, row.names = FALSE)
cat("(err_r: max |r_i/r_i^EQ - 1|, eq:reqclosed; err_wgap: eq:wLeq in levels, max |phiL (wL_i - beta Y/L) + (n^L_i - g^L)| / max |n^L_i - g^L|;",
    "dist: max |log pi(T) - log pi^EQ|)\n")
cat("g_A > 0: max_i |wL_i/(beta Y/L) - 1| at T", max(abs(runs[[ks[2]]]$wL[, TT] / (beta * runs[[ks[2]]]$YL[TT]) - 1)), "\n")

cat("\n== Distribution: each share at T against the right side of eq:sharesclosed / eq:sharesclosedL, and eq:exist\n")
print(tab[ks, c("gA", "err_shK", "err_shL", "bYL_eq", "gapmax_eq")], digits = 4, row.names = FALSE)
cat("(eq:exist: beta Y/L = bYL_eq against the largest (n^L_i - g^L)/phiL = gapmax_eq; for g_A > 0 beta Y/L grows without bound)\n")

cat("\n== The two causes\n")
cat("slopes of the log shares at T on log(s_i+phiK alpha) and log psi_i; eq:jointK, eq:jointL give", (1 - beta) / gamma, ",", 1 / gamma,
    "(capital) and", alpha / gamma, ",", 1 / gamma, "(labour)\n")
print(tab[ks, c("gA", "slope_piK_s", "slope_piK_psi", "slope_piL_s", "slope_piL_psi")], digits = 4, row.names = FALSE)
for (j in 1:2) { x <- runs[[ks[j]]]; fb <- n_i > x$gL[TT]
  dL <- log(x$piL[, TT] / jt$piL); dK <- log(x$piK[, TT] / jt$piK)
  cat(glab(gA_grid[j]), ": gap in logs from eq:jointK, eq:jointL at T, largest", max(abs(dK)), "(capital),", max(abs(dL)), "(labour)",
      "; regions with n^L_i > g^L:", sum(fb), ", of which with more labour and capital than there:", sum(fb & dL > 0 & dK > 0),
      "; regions with n^L_i < g^L:", sum(!fb), ", of which with less:", sum(!fb & dL < 0 & dK < 0), "\n") }
cat("g_A = 0: largest labour share", max(eb$piL), "; sd log pi^L_i", sd(log(eb$piL)), "against", sd(log(jt$piL)), "in eq:jointL\n")

cat("\n== Output per head\n")
for (j in 1:2) { x <- runs[[ks[j]]]; gy <- (log(x$y[, TT]) - log(x$y[, 1])) / Tmax
  cat(glab(gA_grid[j]), ": sd log y_i at 0 / T:", sdl(x$y)[1], "/", sdl(x$y)[TT], "; beta-convergence slope", coef(lm(gy ~ log(x$y[, 1])))[2],
      "; cor(log y_i(T), log s_i)", cor(log(x$y[, TT]), log(s_i)), "; cor(log y_i(T), n^L_i)", cor(log(x$y[, TT]), n_i), "\n") }

cat("\n== Uniqueness and speed\n")
for (j in 1:2) cat(glab(gA_grid[j]), ": 3 other draws, largest gap in logs from the equilibrium shares at T, capital",
    max(sapply(draws_g[[j]], function(x) dist_eq(x$piK, eqs[[ks[j]]]$piK)[TT])),
    ", labour", max(sapply(draws_g[[j]], function(x) dist_eq(x$piL, eqs[[ks[j]]]$piL)[TT])), "\n")
cat("half-lives (each run against its own equilibrium) and effect of the intensities on the destination:\n")
print(tab[, c("gA", "phiK", "phiL", "half_life_piK", "half_life_piL", "dist_piK", "dist_piL", "sd_log_r_T", "sd_log_wL_T", "sd_log_piL_T")],
      digits = 4, row.names = FALSE)
cat("Moran I of log pi^K_i / log pi^L_i on the grid (grid.R), t = 0 :", moran(b$piK[, 1]), "/", moran(b$piL[, 1]), "\n")
cat("Moran I of log pi^K_i / log pi^L_i on the grid (grid.R), T, g_A = 0    :", moran(z0$piK[, TT]), "/", moran(z0$piL[, TT]), "\n")
cat("Moran I of log pi^K_i / log pi^L_i on the grid (grid.R), T, g_A = 0.02 :", moran(z2$piK[, TT]), "/", moran(z2$piL[, TT]), "\n")
sink()
cat(readLines(file.path(res_dir, "summary.txt")), sep = "\n")
