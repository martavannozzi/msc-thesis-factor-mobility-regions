###############################################################################
##  n_i.s_i.R  --  Chapter 5, Section 5.3: saving rates and birth rates together
##
##  The saving rates s_i and the birth rates n^L_i are those of Chapter 3 (cap3/n_i.s_i),
##  read from its results so that they are exactly the same: s_i, n^L_i and psi_i are
##  independent. The three models of model_distance.R run with mu_L = mu_K = 2; M1 and M2
##  run again with mu_L = mu_K = 1 for the role of distance.
##  Predictions of Chapter 4:
##    M0: the equilibrium of Chapter 3 (cap3/n_i.s_i), g_A = 0                (prop:exist)
##    M1: g_A = 0, an equilibrium exists and depends on D                     (prop:fexist b)
##    M2: g_A = 0, an equilibrium exists, H/L^eff constant, level set by history
##        (prop:dnisi, with eq:dexist); the e_i/e_j solve eq:edot = 0
##    g_A > 0: no equilibrium in M1, M2                       (prop:fgA, prop:dni a)
##  Three other starts for M2 (history), M1 and M2 up to T = 3000 (they settle slowly or
##  not at all), maps of the shares on the grid.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
fig_dir <- file.path(here, "..", "figures"); res_dir <- file.path(here, "..", "results")
source(file.path(here, "..", "..", "..", "grid.R"))
source(file.path(here, "..", "..", "model_distance.R"))

gA <- 0
c3 <- read.csv(file.path(here, "..", "..", "..", "cap3", "n_i.s_i", "results", "cross_section.csv"))
si <- c3$s_i; ni <- c3$n_i; stopifnot(length(si) == N, length(ni) == N)
piK_c3 <- c3$piK_eq_gA0; piL_c3 <- c3$piL_eq_gA0                   # equilibrium of Chapter 3, g_A = 0
piK_c3g <- c3$piK_eq_gA0.02; piL_c3g <- c3$piL_eq_gA0.02           # shares the economy goes to, g_A > 0
s_nb <- drop(nb %*% si) / rowSums(nb); n_nb <- drop(nb %*% ni) / rowSums(nb)   # neighbours on the grid

## ---- runs (saved in results/*.rds, delete them to run again) -------------------------
cached <- function(file, expr) { f <- file.path(res_dir, file)
  if (file.exists(f)) readRDS(f) else { v <- expr; saveRDS(v, f); v } }
sim <- function(m, ...) simulate(m, s = si, n = ni, gA = gA, ...)
runs  <- cached("runs.rds", setNames(lapply(models, function(m) sim(m, mu = 2)), models))[models]
runs1 <- cached("runs_mu1.rds", setNames(lapply(models[-1], function(m) sim(m, mu = 1)), models[-1]))[models[-1]]
draws <- cached("runs_draws.rds", list(M2 = lapply(1:3, function(k) { set.seed(100 + k)
  sim("M2", mu = 2, K0. = exp(rnorm(N, 0, sd0)), L0. = exp(rnorm(N, 0, sd0))) })))["M2"]
T_long <- 3000; kL <- T_long + 1
runs_long <- cached("runs_long.rds", setNames(lapply(c("M1", "M2"), function(m)
  run_T(T_long, m, mu = 2, s = si, n = ni, gA = 0)), c("M1", "M2")))
runs_gA <- cached("runs_gA.rds", setNames(lapply(models, function(m)
  run_T(T_gA, m, mu = 2, s = si, n = ni, gA = 0.02)), models))[models]

## end of each model: M1 at T = 3000, since it settles only there
fin <- list(M0 = list(piK = runs$M0$piK[, TT], piL = runs$M0$piL[, TT]),
            M1 = list(piK = runs_long$M1$piK[, kL], piL = runs_long$M1$piL[, kL]),
            M2 = list(piK = runs$M2$piK[, TT], piL = runs$M2$piL[, TT]))
gapK <- sapply(fin, function(x) log(x$piK / fin$M0$piK)); gapL <- sapply(fin, function(x) log(x$piL / fin$M0$piL))
gapL1 <- sapply(runs1, function(x) log(x$piL[, TT] / runs$M0$piL[, TT]))
gapK1 <- sapply(runs1, function(x) log(x$piK[, TT] / runs$M0$piK[, TT]))
settle <- function(x, k = TT) max(abs(log(x$piK[, k] / x$piK[, k - 50])), abs(log(x$piL[, k] / x$piL[, k - 50])))
g_of <- function(v, k = TT) log(v[k] / v[k - 1])

## which rates drive the gaps from M0? own s and n, and those of the neighbours
drivers <- function(g) { f <- lm(g ~ log(si) + log(ni) + log(s_nb) + log(n_nb))
  c(summary(f)$coefficients[-1, "t value"], r2 = summary(f)$r.squared) }

eM2 <- e_formula(runs_long$M2, ni)

## ---- figures ----------------------------------------------------------------------
## gaps from M0: capital against own saving rate, labour against own birth rate
png(file.path(fig_dir, "gaps.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
matplot(log(si), gapK[, -1], pch = 19, cex = .5, col = mod_col[-1], xlab = "log s_i",
        ylab = "log of capital share relative to M0", main = "capital share"); abline(h = 0, lty = 2)
legend("topleft", c("M1, friction (T = 3000)", mod_lab["M2"]), col = mod_col[-1], pch = 19, bty = "n")
matplot(log(ni), gapL[, -1], pch = 19, cex = .5, col = mod_col[-1], xlab = "log n_i",
        ylab = "log of labour share relative to M0", main = "labour share"); abline(h = 0, lty = 2)
invisible(dev.off())

## the level: H/L^eff over time up to T = 3000 (M2 long run), e_i at T against the birth rate
png(file.path(fig_dir, "level.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
plot(0:T_long, runs_long$M2$HLe / runs_long$M2$HL, type = "l", lwd = 2, col = mod_col["M2"], xlab = "t",
     ylab = "(H/L^eff) / (H/L)", main = "the level, M2", ylim = c(1, max(runs_long$M2$HLe / runs_long$M2$HL)))
abline(h = 1, lty = 2)
plot(log(ni), runs$M2$e[, TT] / max(runs$M2$e[, TT]), pch = 19, cex = .5,
     col = mod_col["M2"], ylim = c(0, 1), xlab = "log n_i", ylab = "",
     main = "e_i at T in M2, relative to its highest")
invisible(dev.off())

## history: the level for four starts, M2
png(file.path(fig_dir, "history.png"), 750, 500, res = 120)
par(mar = c(4, 4.2, 3, 1))
dcol <- c("black", "#1b6ca8", "#d1495b", "#2a9d8f")
matplot(times, sapply(c(list(runs$M2), draws$M2), function(x) x$HLe / x$HL), type = "l", lty = 1, lwd = 2,
        col = dcol, xlab = "t", ylab = "(H/L^eff) / (H/L)", main = paste0(mod_lab["M2"], ": 4 starts")); abline(h = 1, lty = 2)
invisible(dev.off())

## role of distance: gaps from M0, exponent 2 and 1 (M1 with exponent 2 at T = 3000)
png(file.path(fig_dir, "mu.png"), 1000, 1000, res = 120)
par(mfrow = c(2, 2), mar = c(4, 4.2, 3, 1))
for (v in list(list(gapK, gapK1, si, "log s_i", "capital"), list(gapL, gapL1, ni, "log n_i", "labour"))) {
  for (m in models[-1]) {
    plot(log(v[[3]]), v[[1]][, m], pch = 19, cex = .5, col = "#1b6ca8", ylim = range(v[[1]][, -1], v[[2]]),
         xlab = v[[4]], ylab = paste("log of", v[[5]], "share relative to M0"), main = mod_lab[m])
    points(log(v[[3]]), v[[2]][, m], pch = 19, cex = .5, col = "#2a9d8f"); abline(h = 0, lty = 2)
    legend("topleft", c("exponent 2", "exponent 1"), col = c("#1b6ca8", "#2a9d8f"), pch = 19, bty = "n")
  }
}
invisible(dev.off())

## maps on the grid: capital shares (top) and labour shares (bottom), M1 at T = 3000
share_map(file.path(fig_dir, "map.png"),
          c(setNames(lapply(fin, `[[`, "piK"), paste0("pi^K_i, ", models)),
            setNames(lapply(fin, `[[`, "piL"), paste0("pi^L_i, ", models))),
          w = 1400, h = 1000, lay = matrix(c(1:3, 7, 4:6, 7), 2, byrow = TRUE), widths = c(1, 1, 1, 0.25))

## growing technology: distance from the shares of Chapter 3, and the level
tg <- 0:T_gA; Tg <- T_gA + 1
dLg <- sapply(runs_gA, function(x) apply(abs(log(x$piL / piL_c3g)), 2, max))
dKg <- sapply(runs_gA, function(x) apply(abs(log(x$piK / piK_c3g)), 2, max))
png(file.path(fig_dir, "growing.png"), 1500, 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4.2, 3, 1))
matplot(tg, dLg, type = "l", lty = 1, lwd = 2, col = mod_col, log = "y", xlab = "t",
        ylab = "distance from the shares of Chapter 3", main = "labour shares, g_A > 0")
legend("bottomleft", mod_lab, col = mod_col, lwd = 2, bty = "n")
matplot(tg, sapply(runs_gA, function(x) x$HLe / x$HL), type = "l", lty = 1, lwd = 2, col = mod_col,
        xlab = "t", ylab = "(H/L^eff) / (H/L)", main = "the level, g_A > 0"); abline(h = 1, lty = 2)
invisible(dev.off())

## ---- results ----------------------------------------------------------------------
## summary table: one row per model (M1 at T = 3000)
endrun <- list(M0 = runs$M0, M1 = runs_long$M1, M2 = runs$M2)
kend <- c(M0 = TT, M1 = kL, M2 = TT)
tab <- data.frame(model = models,
  T_end = kend - 1, settle_last50 = sapply(models, function(m) settle(endrun[[m]], kend[m])),
  max_gapK = apply(abs(gapK), 2, max), median_gapK = apply(abs(gapK), 2, median),
  max_gapL = apply(abs(gapL), 2, max), median_gapL = apply(abs(gapL), 2, median),
  cor_gapK_s = c(NA, cor(gapK[, -1], log(si))), cor_gapL_n = c(NA, cor(gapL[, -1], log(ni))),
  moranK = sapply(fin, function(x) moran(x$piK)), moranL = sapply(fin, function(x) moran(x$piL)),
  level = sapply(models, function(m) endrun[[m]]$HLe[kend[m]] / endrun[[m]]$HL[kend[m]]),
  e_min = sapply(models, function(m) min(endrun[[m]]$e[, kend[m]])),
  lossL_rate = sapply(models, function(m) { x <- endrun[[m]]; k <- kend[m]; (x$lossL[k] - x$lossL[k - 1]) / x$Let[k] }),
  lossK_rate = sapply(models, function(m) { x <- endrun[[m]]; k <- kend[m]; (x$lossK[k] - x$lossK[k - 1]) / x$Kt[k] }),
  half_life_piL = sapply(runs, function(x) half_life(dist_eq(x$piL, x$piL[, TT]))), row.names = NULL)
tab_nb <- data.frame(model = rep(models[-1], 2), share = rep(c("capital", "labour"), each = length(models) - 1),
  t(cbind(apply(gapK[, -1], 2, drivers), apply(gapL[, -1], 2, drivers))), row.names = NULL)
names(tab_nb)[3:6] <- c("t_own_s", "t_own_n", "t_nb_s", "t_nb_n")
tab1 <- data.frame(model = models[-1], settle_last50 = sapply(runs1, settle),
  max_gapK = apply(abs(gapK1), 2, max), max_gapL = apply(abs(gapL1), 2, max),
  level_T = sapply(runs1, function(x) x$HLe[TT] / x$HL[TT]), row.names = NULL)
tab_g <- data.frame(model = models, settle_last50 = sapply(runs_gA, settle, k = Tg),
  dist_piK_T = dKg[Tg, ], dist_piL_T = dLg[Tg, ],
  level_T = sapply(runs_gA, function(x) x$HLe[Tg] / x$HL[Tg]),
  level_change_last50 = sapply(runs_gA, function(x) (x$HLe[Tg] / x$HL[Tg]) / (x$HLe[Tg - 50] / x$HL[Tg - 50]) - 1),
  row.names = NULL)
write.csv(tab, file.path(res_dir, "summary.csv"), row.names = FALSE)
write.csv(tab_nb, file.path(res_dir, "summary_neighbours.csv"), row.names = FALSE)
write.csv(tab1, file.path(res_dir, "summary_mu1.csv"), row.names = FALSE)
write.csv(tab_g, file.path(res_dir, "summary_gA.csv"), row.names = FALSE)
write.csv(data.frame(i = 1:N, s_i = si, n_i = ni, s_nb = s_nb, n_nb = n_nb, piK = sapply(fin, `[[`, "piK"),
                     piL = sapply(fin, `[[`, "piL"), e_M2_T = runs$M2$e[, TT]),
          file.path(res_dir, "cross_section.csv"), row.names = FALSE)

lev <- sapply(c(list(runs$M2), draws$M2), function(x) x$HLe[TT] / x$HL[TT])
sink(file.path(res_dir, "summary.txt"))
cat("saving and birth rates together (Chapter 3 draws): s_i in", round(range(si), 4), ", n_i in", round(range(ni), 4),
    ", cor(s_i, n_i)", round(cor(si, ni), 3), ", g_A =", gA, ", mu_L = mu_K = 2 (and 1), N =", N, "\n")
cat("existence condition eq:dexist, phi_K alpha (s_max - s_min) < s_min s_max :",
    signif(phiK * alpha * (max(si) - min(si)), 3), "<", signif(min(si) * max(si), 3), "\n")
cat("M0 against the equilibrium of Chapter 3, max |log| at T, capital / labour :",
    signif(max(abs(log(runs$M0$piK[, TT] / piK_c3))), 3), "/", signif(max(abs(log(runs$M0$piL[, TT] / piL_c3))), 3), "\n")
cat("M1 at T = 600 (not used, it has not settled): largest change over the last 50 periods", signif(settle(runs$M1), 3), "\n\n")
cat("summary table (M1 at T = 3000, the others at T = 600):\n"); print(tab, digits = 3, row.names = FALSE)
cat("\nwhat drives the gaps from M0: t statistics of log own s, own n, neighbours' s, neighbours' n\n")
print(tab_nb, digits = 3, row.names = FALSE)
cat("\nexponent 1, T = 600:\n"); print(tab1, digits = 3, row.names = FALSE)
cat("history, (H/L^eff)/(H/L) at T for 4 starts, M2 :", round(lev, 4), "\n")
cat("H/L of the 4 starts :", round(sapply(c(list(runs$M2), draws$M2), function(x) x$HL[1]), 3), "\n")
kk <- c(0, 600, 1000, 2000, 3000) + 1
cat("M2 up to T = 3000, t :", kk - 1, "\n  (H/L^eff)/(H/L) :", round((runs_long$M2$HLe / runs_long$M2$HL)[kk], 3),
    "\n  min e_i :", signif(apply(runs_long$M2$e, 2, min)[kk], 3),
    "\n  largest change of the shares over 50 periods :", signif(sapply(kk[-1], function(k) settle(runs_long$M2, k)), 3),
    "\n  e_i at T = 3000 against eq:edot = 0, max |log| :", signif(max(abs(log(runs_long$M2$e[, kL] / eM2))), 3), "\n")
cat("uniqueness, M2: largest gap in logs of the shares at T of the 3 other starts from the first, capital / labour :",
    signif(max(sapply(draws$M2, function(x) max(abs(log(x$piK[, TT] / runs$M2$piK[, TT]))))), 3), "/",
    signif(max(sapply(draws$M2, function(x) max(abs(log(x$piL[, TT] / runs$M2$piL[, TT]))))), 3), "\n")
cat("\n---- g_A = 0.02, T =", T_gA, " (shares compared with those of Chapter 3 with g_A > 0) ----\n")
print(tab_g, digits = 3, row.names = FALSE)
sink()
cat(readLines(file.path(res_dir, "summary.txt")), sep = "\n")

###############################################################################
## ---- check: M1 with the birth rates of this section and a common saving rate --------
## Is the higher Moran's I of M1 due to the saving rates or to the different n_i?
###############################################################################
M1n <- cached("runs_M1_common_s.rds", run_T(T_long, "M1", mu = 2, s = s0, n = ni, gA = 0))
sink(file.path(res_dir, "summary.txt"), append = TRUE)
cat("\nM1 at T = 3000, Moran I of log pi^L_i: these n_i with common s", round(moran(M1n$piL[, kL]), 3),
    "; these n_i with s_i", round(moran(runs_long$M1$piL[, kL]), 3),
    "; Moran I of log n_i", round(moran(ni), 3), "\n")
sink()
M0n <- cached("runs_M0_common_s.rds", simulate("M0", mu = 2, s = s0, n = ni, gA = 0))
gn <- log(M1n$piL[, kL] / M0n$piL[, TT])
sink(file.path(res_dir, "summary.txt"), append = TRUE)
cat("M1 at T = 3000 against M0, these n_i with common s: largest gap of the labour shares", round(max(abs(gn)), 3),
    ", median", round(median(abs(gn)), 3), "; with s_i:", round(max(abs(gapL[, "M1"])), 3), ",", round(median(abs(gapL[, "M1"])), 3), "\n")
sink()

###############################################################################
## ---- output per head (model_distance.R, output_per_head): levels and spatial pattern ----
###############################################################################
ends_y <- list(M0 = runs$M0, M1 = runs_long$M1, M2 = runs$M2)
tab_y <- output_per_head(ends_y, file.path(fig_dir, "map_y.png"))
write.csv(tab_y, file.path(res_dir, "summary_y.csv"), row.names = FALSE)
sink(file.path(res_dir, "summary.txt"), append = TRUE)
cat("\n---- output per head y_i = Y_i/(L_i + H_i), g_A = 0, each model at its last date ----\n")
print(tab_y, digits = 3, row.names = FALSE)
sink()
print(tab_y, digits = 3, row.names = FALSE)
