###############################################################################
##  baseline.R  --  Chapter 3, baseline simulation of the model of Chapter 2
##
##  Common parameters in every region: s, n^L = n^H = n, g_A > 0.
##  Regions differ only in A_i(0), H_i(0) (hence psi_i) and in K_i(0), L_i(0).
##
##  Equations used (labels of 02_the_model.tex):
##    P_i = L_i + H_i                                            (eq:pop)
##    Y_i = A_i K_i^alpha L_i^beta H_i^(1-alpha-beta)            (eq:prod)
##    r_i = alpha Y_i/K_i,  wL_i = beta Y_i/L_i                  (eq:prices)
##    dK_i = s Y_i - delta K_i + phiK alpha (Y_i - K_i Y/K)      (eq:kagg)
##    dL_i = n L_i          + phiL beta  (Y_i - L_i Y/L)         (eq:lagg)
##    dH_i = n H_i,  dA_i = g_A A_i                              (eq:hdot, ass:tech)
##    psi_i = A_i H_i^(1-alpha-beta),  pi^K_i = K_i/K,  pi^L_i = L_i/L
##  Results checked:
##    g^K -> g_BGP + n,  g_BGP = g_A/(1-alpha)                  (eq:E3)
##    Y/K -> (delta + g_BGP + n)/s                               (eq:YKeq)
##    r_i -> alpha (delta + g_BGP + n)/s                         (eq:reqclosed)
##    wL_i -> beta Y/L                                           (eq:bgplab)
##    pi^K_i, pi^L_i -> psi_i^(1/(1-alpha-beta)) / sum_j (...)   (eq:jointK, eq:jointL)
###############################################################################
library(deSolve)

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
fig_dir <- file.path(here, "..", "figures"); res_dir <- file.path(here, "..", "results")
source(file.path(here, "..", "..", "..", "grid.R"))      # fixed position of the regions, maps

## ---- parameters ---------------------------------------------------------------
N <- 225; alpha <- 0.33; beta <- 0.33; gamma <- 1 - alpha - beta
s <- 0.20; delta <- 0.025; n <- 0.01; gA <- 0.02
phiK <- 0.02; phiL <- 0.20
sd0 <- 0.40; sdA <- 0.20            # sd of log K_i(0), log L_i(0), log H_i(0); sd of log A_i(0)
Tmax <- 600; times <- 0:Tmax; TT <- length(times)
gBGP <- gA / (1 - alpha)

set.seed(42)
A0 <- exp(rnorm(N, 0, sdA)); H0 <- exp(rnorm(N, 0, sd0))
K0 <- exp(rnorm(N, 0, sd0)); L0 <- exp(rnorm(N, 0, sd0))

## ---- model ----------------------------------------------------------------------
## state = (log K_i, log L_i); A_i(t) = A_i(0) e^(gA t), H_i(t) = H_i(0) e^(n t)
lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }   # log of a sum of exponentials, no overflow
simulate <- function(K0, L0, phiK, phiL) {
  rhs <- function(t, x, p) {                     # p unused, required by deSolve
    lK <- x[1:N]; lL <- x[N + 1:N]
    lY <- log(A0) + gA * t + alpha * lK + beta * lL + gamma * (log(H0) + n * t)
    YK <- exp(lse(lY) - lse(lK)); YL <- exp(lse(lY) - lse(lL))
    list(c(s * exp(lY - lK) - delta + phiK * alpha * (exp(lY - lK) - YK),   # eq:kagg / K_i
           n + phiL * beta * (exp(lY - lL) - YL)))                           # eq:lagg / L_i
  }
  sol <- ode(c(log(K0), log(L0)), times, rhs, NULL, method = "lsoda", rtol = 1e-10, atol = 1e-12)
  stopifnot(nrow(sol) == TT)
  K <- t(exp(sol[, 1 + 1:N])); L <- t(exp(sol[, 1 + N + 1:N]))
  A <- A0 * exp(outer(rep(gA, N), times)); H <- H0 * exp(outer(rep(n, N), times))
  Y <- A * K^alpha * L^beta * H^gamma; P <- L + H
  Kt <- colSums(K); Lt <- colSums(L); Yt <- colSums(Y)
  list(K = K, L = L, H = H, A = A, Y = Y, P = P, Kt = Kt, Lt = Lt, Yt = Yt,
       r = alpha * Y / K, wL = beta * Y / L, y = Y / P,
       piK = sweep(K, 2, Kt, "/"), piL = sweep(L, 2, Lt, "/"), psi = A * H^gamma,
       gK = s * Yt / Kt - delta)                      # growth of aggregate capital, eq:gkagg (s common)
}

## equilibrium shares, eq:jointK and eq:jointL with common s: both equal psi_i^(1/gamma) normalised.
## psi_i(t)/psi_j(t) is constant in time, so the shares do not depend on the date used.
pi_eq <- function(psi) { w <- psi^(1 / gamma); w / sum(w) }

## distance of the simulated shares from the equilibrium shares, and its half-life
dist_eq <- function(pi_sim, pi_star) apply(abs(log(sweep(pi_sim, 1, pi_star, "/"))), 2, max)
half_life <- function(d) times[which(d <= d[1] / 2)[1]]

## ---- baseline run ---------------------------------------------------------------
b <- simulate(K0, L0, phiK, phiL)
piK_star <- pi_eq(b$psi[, 1]); piL_star <- piK_star
r_star  <- alpha * (delta + gBGP + n) / s                     # eq:reqclosed
YK_star <- (delta + gBGP + n) / s                              # eq:YKeq
sdl <- function(M) apply(log(M), 2, sd)

## check: the collapsed flow eq:kagg equals the bilateral sum of eq:kdot at t = 0
flowK_bilateral <- phiK * sapply(1:N, function(i) sum((b$r[i, 1] - b$r[, 1]) * K0[i] * K0 / b$Kt[1]))
flowK_collapsed <- phiK * alpha * (b$Y[, 1] - K0 * b$Yt[1] / b$Kt[1])
flowL_bilateral <- phiL * sapply(1:N, function(i) sum((b$wL[i, 1] - b$wL[, 1]) * L0[i] * L0 / b$Lt[1]))
flowL_collapsed <- phiL * beta * (b$Y[, 1] - L0 * b$Yt[1] / b$Lt[1])
stopifnot(max(abs(flowK_bilateral - flowK_collapsed)) < 1e-10,
          max(abs(flowL_bilateral - flowL_collapsed)) < 1e-10)

## ---- uniqueness: other initial draws of K_i(0), L_i(0), same psi_i ------------------
draws <- lapply(1:3, function(k) { set.seed(100 + k)
  simulate(exp(rnorm(N, 0, sd0)), exp(rnorm(N, 0, sd0)), phiK, phiL) })

## ---- mobility intensities: only the speed changes -------------------------------------
phiK_grid <- c(0.01, 0.02, 0.05); phiL_grid <- c(0.10, 0.20, 0.50)
runs_K <- lapply(phiK_grid, function(p) simulate(K0, L0, p, phiL))
runs_L <- lapply(phiL_grid, function(p) simulate(K0, L0, phiK, p))

## ---- figures ---------------------------------------------------------------------
samp <- sort(sample(N, 40)); cols <- hcl.colors(40, "viridis")
mp <- function(M, main, ylab = "", ...) matplot(times, t(M[samp, ]), type = "l", lty = 1, lwd = .7,
                                            col = cols, xlab = "t", ylab = ylab, main = main, ...)
hp <- function(v, main, col) { hist(v, breaks = 30, freq = FALSE, col = col, border = "white",
                                    main = main, xlab = "", ylab = "density"); lines(density(v), lwd = 2) }

png(file.path(fig_dir, "initial_distributions.png"), 1500, 800, res = 120)
par(mfrow = c(2, 4), mar = c(4, 4.2, 3, 1))
hp(A0, "A_i(0)", "#9ebcda"); hp(H0, "H_i(0)", "#fa9fb5"); hp(K0, "K_i(0)", "#a1d99b"); hp(L0, "L_i(0)", "#fdae6b")
hp(b$psi[, 1], "psi_i(0)", "#bcbddc"); hp(b$piK[, 1], "pi^K_i(0)", "#c6dbef")
hp(b$piL[, 1], "pi^L_i(0)", "#9ecae1"); hp(b$y[, 1], "y_i(0)", "#c7e9c0")
invisible(dev.off())

png(file.path(fig_dir, "aggregates.png"), 1500, 500, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4.2, 3, 1))
plot(times, b$gK, type = "l", lwd = 2, xlab = "t", ylab = "", ylim = c(0, 0.1),
     main = "g^K"); abline(h = gBGP + n, lty = 2, col = "red", lwd = 2)
plot(times, b$Yt / b$Kt, type = "l", lwd = 2, xlab = "t", ylab = "",
     main = "Y/K"); abline(h = YK_star, lty = 2, col = "red", lwd = 2)
plot(times, sdl(b$r), type = "l", lwd = 2, xlab = "t", ylab = "sd of logs", ylim = c(0, max(sdl(b$r), sdl(b$wL))),
     main = "sd of log r_i (black), log wL_i (blue)"); lines(times, sdl(b$wL), lwd = 2, col = "#1b6ca8")
invisible(dev.off())

png(file.path(fig_dir, "prices.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
mp(b$r, "r_i", log = "y"); abline(h = r_star, lty = 2, col = "red", lwd = 2)
mp(sweep(b$wL, 2, beta * b$Yt / b$Lt, "/"), "wL_i / (beta Y/L)"); abline(h = 1, lty = 2, col = "red", lwd = 2)
invisible(dev.off())

png(file.path(fig_dir, "shares.png"), 1500, 500, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4.2, 3, 1))
mp(b$piK, "pi^K_i", log = "y"); mp(b$piL, "pi^L_i", log = "y")
plot(piK_star, b$piK[, TT], pch = 19, cex = .5, col = "#1b6ca8", log = "xy",
     xlab = "equilibrium shares", ylab = "simulated shares at T",
     main = "pi^K_i (dots), pi^L_i (crosses)")
points(piL_star, b$piL[, TT], pch = 4, cex = .6, col = "#d1495b"); abline(0, 1, lty = 2)
invisible(dev.off())

## distribution of the shares over all N regions, t = 0 against T, as in initial_distributions.png;
## the dashed line is the mean share 1/N, the same at every date
hd <- function(v0, vT, main) { br <- seq(0, 1.001 * max(v0, vT), length.out = 41)
  h0 <- hist(v0, br, plot = FALSE); hT <- hist(vT, br, plot = FALSE); d0 <- density(v0, from = 0); dT <- density(vT, from = 0)
  plot(h0, freq = FALSE, col = adjustcolor("#9ecae1", .6), border = "white", main = main, xlab = "", ylab = "density",
       ylim = c(0, max(h0$density, hT$density, d0$y, dT$y)))
  plot(hT, freq = FALSE, col = adjustcolor("#d1495b", .45), border = "white", add = TRUE)
  lines(d0, lwd = 2, col = "#1b6ca8"); lines(dT, lwd = 2, col = "#7a1f2b"); abline(v = 1 / N, lty = 2)
  legend("topright", c("t = 0", "T"), fill = c(adjustcolor("#9ecae1", .6), adjustcolor("#d1495b", .45)), border = "white", bty = "n") }
png(file.path(fig_dir, "shares_dist.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
hd(b$piK[, 1], b$piK[, TT], "pi^K_i"); hd(b$piL[, 1], b$piL[, TT], "pi^L_i")
invisible(dev.off())

png(file.path(fig_dir, "shares_psi.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
fitK <- lm(log(b$piK[, TT]) ~ log(b$psi[, 1])); fitL <- lm(log(b$piL[, TT]) ~ log(b$psi[, 1]))
plot(log(b$psi[, 1]), log(b$piK[, TT]), pch = 19, cex = .5, xlab = "log psi_i", ylab = "log pi^K_i (T)",
     main = sprintf("pi^K_i: slope %.3f", coef(fitK)[2])); abline(fitK, col = "red", lwd = 2)
plot(log(b$psi[, 1]), log(b$piL[, TT]), pch = 19, cex = .5, xlab = "log psi_i", ylab = "log pi^L_i (T)",
     main = sprintf("pi^L_i: slope %.3f", coef(fitL)[2])); abline(fitL, col = "red", lwd = 2)
invisible(dev.off())

png(file.path(fig_dir, "convergence.png"), 1500, 500, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4.2, 3, 1))
mp(sweep(b$y, 2, exp(gBGP * times), "/"), "y_i, detrended", log = "y")
g <- (log(b$y[, TT]) - log(b$y[, 1])) / Tmax; fitg <- lm(g ~ log(b$y[, 1]))
plot(log(b$y[, 1]), g, pch = 19, cex = .5, xlab = "log y_i(0)", ylab = "mean growth of y_i",
     main = sprintf("beta-convergence: slope %.4f", coef(fitg)[2])); abline(fitg, col = "red", lwd = 2)
plot(times, sdl(b$y), type = "l", lwd = 2, xlab = "t", ylab = "sd of log y_i", main = "sigma-convergence")
invisible(dev.off())

png(file.path(fig_dir, "uniqueness.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
dcol <- c("black", "#1b6ca8", "#d1495b", "#2a9d8f")
plot(times, dist_eq(b$piK, piK_star), type = "l", lwd = 2, log = "y", xlab = "t",
     ylab = "distance from equilibrium", main = "4 initial draws")
for (k in 1:3) lines(times, dist_eq(draws[[k]]$piK, piK_star), lwd = 2, col = dcol[k + 1])
plot(piK_star, b$piK[, TT], pch = 19, cex = .5, log = "xy", xlab = "equilibrium pi^K_i", ylab = "simulated pi^K_i (T)",
     main = "4 initial draws")
for (k in 1:3) points(piK_star, draws[[k]]$piK[, TT], pch = 19, cex = .5, col = dcol[k + 1]); abline(0, 1, lty = 2)
invisible(dev.off())

png(file.path(fig_dir, "mobility.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
plot(NA, xlim = c(0, 300), ylim = c(1e-6, 5), log = "y", xlab = "t", ylab = "distance from equilibrium",
     main = "capital shares")
for (k in 1:3) lines(times, dist_eq(runs_K[[k]]$piK, piK_star), lwd = 2, col = dcol[k])
legend("topright", legend = paste("phi_K =", phiK_grid), col = dcol[1:3], lwd = 2, bty = "n")
plot(NA, xlim = c(0, 300), ylim = c(1e-6, 5), log = "y", xlab = "t", ylab = "distance from equilibrium",
     main = "labour shares")
for (k in 1:3) lines(times, dist_eq(runs_L[[k]]$piL, piL_star), lwd = 2, col = dcol[k])
legend("topright", legend = paste("phi_L =", phiL_grid), col = dcol[1:3], lwd = 2, bty = "n")
invisible(dev.off())

## maps of the shares on the fixed grid of grid.R: t = 0 against T. The position plays no role in the
## model, so the map at T is a patchwork. Same grid and colour scale as the maps of Chapter 5.
share_map(file.path(fig_dir, "map.png"), list("pi^K_i(0)" = b$piK[, 1], "pi^K_i(T)" = b$piK[, TT],
                                          "pi^L_i(T)" = b$piL[, TT]))

## ---- results ---------------------------------------------------------------------
trend <- exp(gBGP * times)                        # y and wL grow at g_BGP on the balanced path: detrended
v <- list(y_detr = sweep(b$y, 2, trend, "/"), r = b$r, wL_detr = sweep(b$wL, 2, trend, "/"),
          P = b$P, piK = b$piK, piL = b$piL)
tab <- data.frame(var = names(v), mean_0 = sapply(v, function(M) mean(M[, 1])),
                  mean_T = sapply(v, function(M) mean(M[, TT])),
                  sd_log_0 = sapply(v, function(M) sdl(M)[1]), sd_log_T = sapply(v, function(M) sdl(M)[TT]),
                  row.names = NULL)
write.csv(tab, file.path(res_dir, "summary.csv"), row.names = FALSE)
write.csv(data.frame(t = times, K = b$Kt, L = b$Lt, Y = b$Yt, YK = b$Yt / b$Kt, gK = b$gK,
                     sd_log_r = sdl(b$r), sd_log_wL = sdl(b$wL), sd_log_y = sdl(b$y), sd_log_LP = sdl(b$L / b$P),
                     dist_piK = dist_eq(b$piK, piK_star), dist_piL = dist_eq(b$piL, piL_star)),
          file.path(res_dir, "aggregates.csv"), row.names = FALSE)
write.csv(data.frame(i = 1:N, A0 = A0, H0 = H0, K0 = K0, L0 = L0, psi0 = b$psi[, 1],
                     y0 = b$y[, 1], r0 = b$r[, 1], wL0_rel = b$wL[, 1] / (beta * b$Yt[1] / b$Lt[1]),
                     y_T = b$y[, TT], r_T = b$r[, TT], wL_T = b$wL[, TT],
                     piK_T = b$piK[, TT], piL_T = b$piL[, TT], pi_eq = piK_star,
                     r_min = apply(b$r, 1, min), t_r_min = times[apply(b$r, 1, which.min)]),
          file.path(res_dir, "cross_section.csv"), row.names = FALSE)
mob <- rbind(data.frame(param = "phi_K", value = phiK_grid,
                        half_life_piK = sapply(runs_K, function(x) half_life(dist_eq(x$piK, piK_star))),
                        half_life_piL = sapply(runs_K, function(x) half_life(dist_eq(x$piL, piL_star))),
                        max_dist_piK_T = sapply(runs_K, function(x) dist_eq(x$piK, piK_star)[TT])),
             data.frame(param = "phi_L", value = phiL_grid,
                        half_life_piK = sapply(runs_L, function(x) half_life(dist_eq(x$piK, piK_star))),
                        half_life_piL = sapply(runs_L, function(x) half_life(dist_eq(x$piL, piL_star))),
                        max_dist_piK_T = sapply(runs_L, function(x) dist_eq(x$piK, piK_star)[TT])))
write.csv(mob, file.path(res_dir, "mobility.csv"), row.names = FALSE)

sink(file.path(res_dir, "summary.txt"))
cat("baseline: s =", s, ", n =", n, ", g_A =", gA, "(g_BGP =", round(gBGP, 5), "), delta =", delta,
    ", phi_K =", phiK, ", phi_L =", phiL, ", N =", N, ", T =", Tmax, "\n\n")
print(tab, digits = 4)
cat("\nbilateral flows (eq:kdot, eq:ldot) = collapsed flows (eq:kagg, eq:lagg) at t=0 : OK to 1e-10\n")
cat("g^K at 0 / T      vs  g_BGP + n           (eq:E3)        :", b$gK[1], "/", b$gK[TT], "vs", gBGP + n, "; first t with |g^K - (g_BGP+n)| < 1e-3:", times[which(abs(b$gK - (gBGP + n)) < 1e-3)[1]], "\n")
cat("r_i(0) range / wL_i(0)/(beta Y/L) range / pi^K_i(0) N range     :", range(b$r[, 1]), "/", range(b$wL[, 1] / (beta * b$Yt[1] / b$Lt[1])), "/", range(b$piK[, 1] * N), "\n")
cat("Y/K at T          vs  (delta+g_BGP+n)/s   (eq:YKeq)      :", b$Yt[TT] / b$Kt[TT], "vs", YK_star, "\n")
cat("max |r_i(T)/r* - 1|,  r* = alpha(delta+g_BGP+n)/s (eq:reqclosed) :", max(abs(b$r[, TT] / r_star - 1)), "\n")
r_min <- apply(b$r, 1, min); t_r_min <- times[apply(b$r, 1, which.min)]
und <- r_min < 0.99 * r_star & t_r_min > 0            # dips below r* after t = 0
cat("r* = alpha(delta+g_BGP+n)/s =", r_star, "; regions whose r_i(t) dips >1% below r* (undershoot):", sum(und), "of", N,
    "; largest dip:", min(r_min[und] / r_star - 1), "; t of the dip in", range(t_r_min[und]), "\n")
cat("max |wL_i(T)/(beta Y/L) - 1|                     (eq:bgplab)   :", max(abs(b$wL[, TT] / (beta * b$Yt[TT] / b$Lt[TT]) - 1)), "\n")
cat("max |log pi^K_i(T) - log pi^K_i*|                (eq:jointK)   :", dist_eq(b$piK, piK_star)[TT], "\n")
cat("max |log pi^L_i(T) - log pi^L_i*|                (eq:jointL)   :", dist_eq(b$piL, piL_star)[TT], "\n")
cat("slope log pi^K_i(T) on log psi_i, theory 1/(1-a-b) =", 1 / gamma, ":", coef(fitK)[2], "\n")
cat("slope log pi^L_i(T) on log psi_i, theory 1/(1-a-b) =", 1 / gamma, ":", coef(fitL)[2], "\n")
cat("beta-convergence slope of Y_i/P_i                              :", coef(fitg)[2], "\n")
cat("sd(log Y_i/P_i) at 0 / T                                       :", sdl(b$y)[1], "/", sdl(b$y)[TT], "\n")
LP <- b$L / b$P; tmin <- which.min(sdl(b$y))
cat("min sd(log Y_i/P_i) and its t                                  :", sdl(b$y)[tmin], "at t =", times[tmin], "\n")
cat("y_i = (wL_i/beta)(L_i/P_i) (eq:prices): max rel err             :", max(abs(b$wL / beta * LP / b$y - 1)), "\n")
cat("sd(log L_i/P_i) at 0 / t of min / T                            :", sdl(LP)[1], "/", sdl(LP)[tmin], "/", sdl(LP)[TT], "\n")
cat("cor(log wL_i, log L_i/P_i) at 0 ; cor(log L_i/P_i(T), log psi_i):", cor(log(b$wL[, 1]), log(LP[, 1])), ";", cor(log(LP[, TT]), log(b$psi[, 1])), "\n")
cat("half-life of max |log pi^K_i - log pi^K_i*|, baseline          :", half_life(dist_eq(b$piK, piK_star)), "\n")
cat("half-life of max |log pi^L_i - log pi^L_i*|, baseline          :", half_life(dist_eq(b$piL, piL_star)), "\n")
cat("uniqueness: max |log pi^K_i(T) - log pi^K_i*| over 3 other draws:",
    max(sapply(draws, function(x) dist_eq(x$piK, piK_star)[TT])), "\n\n")
cat("mobility intensities (half-lives in units of t):\n"); print(mob, digits = 4, row.names = FALSE)
cat("Moran I of log pi^K_i / log pi^L_i on the grid (grid.R), t = 0 :", moran(b$piK[, 1]), "/", moran(b$piL[, 1]), "\n")
cat("Moran I of log pi^K_i / log pi^L_i on the grid (grid.R), T     :", moran(b$piK[, TT]), "/", moran(b$piL[, TT]), "\n")
sink()
cat(readLines(file.path(res_dir, "summary.txt")), sep = "\n")
