###############################################################################
##  common.R  --  Chapter 5, Section 5.2: common rates
##
##  All regions share s, n and g_A = 0. The three models M0-M2 of model_distance.R
##  run on the economy of Chapter 3, with mu_L = mu_K = 2.
##  Predictions of Chapter 4 (checked below):
##    shares at T -> closed form, the same in every model   (eq:fclosed, eq:dclosedK/L)
##    Y/K -> (delta + n)/s                                   (eq:YKeq with g_A = 0)
##    H/L^eff -> H/L in M0, M1; above H/L in M2              (cor:dequal)
##    near the end moves waste labour in M2: V^L < W         (prop:lwaste)
##  g_A = 0: with common rates the shares do not depend on g_A, and the convergence
##  results of Chapter 4 are proved for g_A = 0.
##  Uniqueness: three other draws of K_i(0), L_i(0) for M2, the model where the level
##  could depend on the start.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
fig_dir <- file.path(here, "..", "figures"); res_dir <- file.path(here, "..", "results")
source(file.path(here, "..", "..", "..", "grid.R"))
source(file.path(here, "..", "..", "model_distance.R"))

gA <- 0; mu <- 2
## ---- runs (about 15 minutes; saved in results/runs.rds, delete it to run again) --------
f_runs <- file.path(res_dir, "runs.rds")
if (file.exists(f_runs)) { z <- readRDS(f_runs); runs <- z$runs[models]; draws <- z$draws["M2"] } else {
  runs <- setNames(lapply(models, function(m) simulate(m, mu = mu, gA = gA)), models)
  draws <- list(M2 = lapply(1:3, function(k) { set.seed(100 + k)
    simulate("M2", mu = mu, gA = gA, K0. = exp(rnorm(N, 0, sd0)), L0. = exp(rnorm(N, 0, sd0))) }))
  saveRDS(list(runs = runs, draws = draws), f_runs)
}

pi_star <- pi_eq(runs$M0$psi[, 1])               # closed form, the same for every model
YK_star <- (delta + n0) / s0
dK <- sapply(runs, function(x) dist_eq(x$piK, pi_star))   # distance from the closed form, TT x 3
dL <- sapply(runs, function(x) dist_eq(x$piL, pi_star))

## ---- figures ----------------------------------------------------------------------
## shares at T against the closed form, one panel per model (as shares.png of Chapter 3)
png(file.path(fig_dir, "shares_eq.png"), 1500, 500, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4.2, 3, 1))
for (m in models) {
  plot(pi_star, runs[[m]]$piK[, TT], pch = 19, cex = .5, col = "#1b6ca8", log = "xy",
       xlab = "closed form", ylab = "simulated share at T", main = mod_lab[m])
  points(pi_star, runs[[m]]$piL[, TT], pch = 4, cex = .6, col = "#d1495b"); abline(0, 1, lty = 2)
}
invisible(dev.off())

## distance from the closed form over time: capital left, labour right (as mobility.png)
png(file.path(fig_dir, "convergence.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
for (v in list(list(dK, "capital shares"), list(dL, "labour shares"))) {
  matplot(times, v[[1]], type = "l", lty = 1, lwd = 2, col = mod_col, log = "y",
          xlab = "t", ylab = "distance from the closed form", main = v[[2]])
  legend("bottomleft", mod_lab, col = mod_col, lwd = 2, bty = "n")
}
invisible(dev.off())

## the level: H/L^eff, labour lost on the way, effective labour per worker
png(file.path(fig_dir, "level.png"), 1500, 500, res = 120)
par(mfrow = c(1, 3), mar = c(4, 4.2, 3, 1))
matplot(times, sapply(runs, function(x) x$HLe), type = "l", lty = 1, lwd = 2, col = mod_col,
        xlab = "t", ylab = "", main = "H/L^eff"); abline(h = runs$M0$HL[1], lty = 2)
legend("topleft", mod_lab, col = mod_col, lwd = 2, bty = "n")
plot(times, runs$M2$lossL / runs$M2$Let[1], type = "l", lwd = 2, col = mod_col["M2"],
     xlab = "t", ylab = "relative to L^eff(0)", main = "labour lost on the way, total, M2")
matplot(times, cbind(colMeans(runs$M2$e), apply(runs$M2$e, 2, min)),
        type = "l", lty = c(1, 2), lwd = 2, col = mod_col["M2"], ylim = c(0, 1),
        xlab = "t", ylab = "", main = "e_i in M2: mean (solid), minimum (dashed)")
invisible(dev.off())

## wasted moves: gain V^L against the value of the labour lost W (prop:lwaste)
png(file.path(fig_dir, "wasted.png"), 750, 500, res = 120)
par(mar = c(4, 4.2, 3, 1))
x <- runs$M2
matplot(times[-1], cbind(x$VL, x$WL)[-1, ], type = "l", lty = 1, lwd = 2, col = c("#1b6ca8", "#d1495b"),
        log = "y", xlab = "t", ylab = "", main = paste0(mod_lab["M2"], ": gain V^L (blue), loss W (red)"))
invisible(dev.off())

## uniqueness: the level for four starts, M2
png(file.path(fig_dir, "uniqueness.png"), 750, 500, res = 120)
par(mar = c(4, 4.2, 3, 1))
dcol <- c("black", "#1b6ca8", "#d1495b", "#2a9d8f")
all4 <- c(list(runs$M2), draws$M2)
matplot(times, sapply(all4, function(x) x$HLe / x$HL[1]), type = "l", lty = 1, lwd = 2, col = dcol,
        xlab = "t", ylab = "(H/L^eff) / (H/L)", main = paste0(mod_lab["M2"], ": 4 starts"))
abline(h = 1, lty = 2)
invisible(dev.off())

## maps on the grid: the start, then the three models at T
share_map(file.path(fig_dir, "map.png"),
          c(list("pi^K_i(0)" = runs$M0$piK[, 1]), setNames(lapply(runs, function(x) x$piK[, TT]),
                                                          paste0("pi^K_i(T), ", models))),
          w = 1800, h = 520)

## ---- results ----------------------------------------------------------------------
tab <- data.frame(model = models,
  dist_piK_T = dK[TT, ], dist_piL_T = dL[TT, ],
  half_life_piK = apply(dK, 2, half_life), half_life_piL = apply(dL, 2, half_life),
  YK_T = sapply(runs, function(x) x$YK[TT]), HL = sapply(runs, function(x) x$HL[TT]),
  HLe_T = sapply(runs, function(x) x$HLe[TT]),
  e_mean_T = sapply(runs, function(x) mean(x$e[, TT])), e_min_T = sapply(runs, function(x) min(x$e[, TT])),
  lossL_T = sapply(runs, function(x) x$lossL[TT] / x$Let[1]), lossK_T = sapply(runs, function(x) x$lossK[TT] / x$Kt[1]),
  moranK_T = sapply(runs, function(x) moran(x$piK[, TT])), row.names = NULL)
write.csv(tab, file.path(res_dir, "summary.csv"), row.names = FALSE)
write.csv(data.frame(t = times, dK = dK, dL = dL, HLe = sapply(runs, function(x) x$HLe),
                     lossL_M2 = runs$M2$lossL, VL_M2 = runs$M2$VL, WL_M2 = runs$M2$WL),
          file.path(res_dir, "aggregates.csv"), row.names = FALSE)
write.csv(data.frame(i = 1:N, pi_eq = pi_star, sapply(runs, function(x) x$piK[, TT]),
                     e_M2_T = runs$M2$e[, TT]),
          file.path(res_dir, "cross_section.csv"), row.names = FALSE)

waste_start <- function(x) { k <- which(x$VL < x$WL & times > 0); if (length(k)) times[k[1]] else NA }
sink(file.path(res_dir, "summary.txt"))
cat("common rates: s =", s0, ", n =", n0, ", g_A =", gA, ", mu_L = mu_K =", mu, ", phi_K =", phiK,
    ", phi_L =", phiL, ", N =", N, ", T =", Tmax, "\n\n")
print(tab, digits = 4, row.names = FALSE)
cat("\nY/K target (delta + n)/s =", YK_star, " ; H/L =", runs$M0$HL[1], "\n")
cat("first t with V^L < W (moves waste labour), M2 :", waste_start(runs$M2), "\n")
## each start has its own H/L, so the level is compared as (H/L^eff)/(H/L), which is one in M0 and M1
cat("uniqueness, (H/L^eff)/(H/L) at T for 4 starts, M2 :",
    round(sapply(all4, function(x) x$HLe[TT] / x$HL[1]), 4), "\n")
cat("gain V^L and loss W at t = 0, 20, 100, T, M2 :", signif(runs$M2$VL[c(1, 21, 101, TT)], 3), "/",
    signif(runs$M2$WL[c(1, 21, 101, TT)], 3), "\n")
cat("uniqueness, max distance of the shares from the closed form at T, M2 :",
    signif(max(sapply(draws$M2, function(x) dist_eq(x$piK, pi_star)[TT])), 3), "\n")
cat("Moran I of log pi^K_i at t = 0 :", moran(runs$M0$piK[, 1]), "\n")
sink()
cat(readLines(file.path(res_dir, "summary.txt")), sep = "\n")

###############################################################################
## ---- growing technology, g_A = 0.02, horizon T_gA = 250 (model_distance.R) ----------
## Runge-Kutta 4 with a step that shortens as wages grow; the shares still have the closed form.
###############################################################################
f_gA <- file.path(res_dir, "runs_gA.rds")
if (file.exists(f_gA)) runs_gA <- readRDS(f_gA)[models] else {
  runs_gA <- setNames(lapply(models, function(m) run_T(T_gA, m, mu = mu, gA = 0.02)), models)
  saveRDS(runs_gA, f_gA)
}
tg <- 0:T_gA; Tg <- T_gA + 1
pi_star_g <- pi_eq(runs_gA$M0$psi[, 1])
dKg <- sapply(runs_gA, function(x) apply(abs(log(x$piK / pi_star_g)), 2, max))
dLg <- sapply(runs_gA, function(x) apply(abs(log(x$piL / pi_star_g)), 2, max))
hl <- function(d) tg[which(d <= d[1] / 2)[1]]

png(file.path(fig_dir, "growing.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
matplot(tg, dKg, type = "l", lty = 1, lwd = 2, col = mod_col, log = "y", xlab = "t",
        ylab = "distance from the closed form", main = "capital shares, g_A > 0")
legend("bottomleft", mod_lab, col = mod_col, lwd = 2, bty = "n")
matplot(tg, sapply(runs_gA, function(x) x$HLe / x$HL[1]), type = "l", lty = 1, lwd = 2, col = mod_col,
        xlab = "t", ylab = "(H/L^eff) / (H/L)", main = "the level, g_A > 0"); abline(h = 1, lty = 2)
invisible(dev.off())

tab_g <- data.frame(model = models, dist_piK_T = dKg[Tg, ], dist_piL_T = dLg[Tg, ],
  half_life_piK = apply(dKg, 2, hl), half_life_piL = apply(dLg, 2, hl),
  YK_T = sapply(runs_gA, function(x) x$YK[Tg]), YK_target = (delta + 0.02 / (1 - alpha) + n0) / s0,
  level_T = sapply(runs_gA, function(x) x$HLe[Tg] / x$HL[1]),
  level_change_last50 = sapply(runs_gA, function(x) x$HLe[Tg] / x$HLe[Tg - 50] - 1),
  e_min_T = sapply(runs_gA, function(x) min(x$e[, Tg])), row.names = NULL)
write.csv(tab_g, file.path(res_dir, "summary_gA.csv"), row.names = FALSE)
sink(file.path(res_dir, "summary.txt"), append = TRUE)
cat("\n---- g_A = 0.02, T =", T_gA, ", exact corner, Runge-Kutta 4 with a shorter step as wages grow ----\n")
print(tab_g, digits = 3, row.names = FALSE)
sink()
print(tab_g, digits = 3, row.names = FALSE)

###############################################################################
## ---- output per head (model_distance.R, output_per_head): levels and spatial pattern ----
###############################################################################
ends_y <- runs
tab_y <- output_per_head(ends_y, file.path(fig_dir, "map_y.png"))
write.csv(tab_y, file.path(res_dir, "summary_y.csv"), row.names = FALSE)
sink(file.path(res_dir, "summary.txt"), append = TRUE)
cat("\n---- output per head y_i = Y_i/(L_i + H_i), g_A = 0, each model at its last date ----\n")
print(tab_y, digits = 3, row.names = FALSE)
sink()
print(tab_y, digits = 3, row.names = FALSE)
