###############################################################################
##  maps.R  --  Chapter 6, from 2000: maps of the European regions
##
##  Runs nothing. Reads the inputs and the runs of runs.R and draws:
##    start.png          the data of 2000 (t = 0): A_i, psi_i, K_i, L_i, H_i, y_i and s_i
##                       (mean 2000-2023) over the mean, colours of the other maps;
##                       n^L_i (mean 2000-2023) per thousand, the same colours centred at 0
##    <var>_<case>.png   for var = L (labour shares), K (capital shares), y (output
##                       per head over the mean) and each case: rows data,
##                       M0, M1, M2; columns 2000 (t = 0), 2023 (t = 23, the check),
##                       2040 (t = 40). Value over the mean, log scale of share_map()
##                       in grid.R (1/10 to 10), Moran's I in titles
##    change.png         change 2000-2023 of the capital shares, of the labour shares
##                       and of y_i, runs against data, one row per model M0, M1, M2,
##                       saving and birth rates of the data, at t = 23 (2023)
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
data_dir <- file.path(here, "..", "data"); res_dir <- file.path(here, "..", "results")
fig_dir <- file.path(here, "..", "figures")
source(file.path(here, "grid.R"))
source(file.path(here, "model_distance.R"))
suppressMessages({library(sf); library(spdep)})

inp <- readRDS(file.path(res_dir, "inputs.rds"))
reg <- readRDS(file.path(data_dir, "regions.rds"))
panel <- readRDS(file.path(data_dir, "panel.rds"))
ids <- inp$ids; N <- length(ids); geo <- st_geometry(reg$geo)
Wm <- listw2mat(nb2listw(knn2nb(knearneigh(reg$cent, k = 5)), style = "W"))
moran <- function(v) { z <- log(v) - mean(log(v)); sum(Wm * outer(z, z)) / sum(z^2) }
yr <- function(y, v) { p <- panel[panel$YEAR == y, ]; p[[v]][match(ids, p$NUTSCODE)] }

## ---- the data of 2000, the colours of the other maps ----------------------------------------
## value over the mean on the log scale of share_map() in grid.R (1/10 to 10); n can be
## negative, so it is per thousand on the same palette centred at zero, with its own key
rel <- function(v) v / mean(v)
map_rel <- function(v, main) {
  z <- pmin(pmax(log10(rel(v)), -map_lim), map_lim)
  plot(geo, col = map_col[round((z + map_lim) / (2 * map_lim) * 100) + 1], border = "white",
       lwd = 0.15, main = main, cex.main = 1.5)
}
map_zero <- function(v, main) {
  m <- max(abs(v)); z <- v / m
  plot(geo, col = map_col[round((z + 1) / 2 * 100) + 1], border = "white", lwd = 0.15,
       main = main, cex.main = 1.5)
  at <- c(-1, -0.5, 0, 0.5, 1)
  legend("topleft", fill = map_col[round((at + 1) / 2 * 100) + 1], border = NA, bty = "n", cex = 1.05,
         legend = formatC(at * m, format = "f", digits = 1))
}
psi0 <- inp$A0 * inp$H0^(1 - inp$alpha - inp$beta)
last <- function(M) rowMeans(M[, 1:24])             # the mean of 2000-2023
png(file.path(fig_dir, "start.png"), 2600, 1300, res = 150)
layout(cbind(matrix(1:8, 2, byrow = TRUE), 9), widths = c(1, 1, 1, 1, 0.3))
par(mar = c(0.5, 0.5, 2.5, 0.5))
map_rel(inp$A0, "Technology A, over the mean")
map_rel(psi0, "Immobile factor psi, over the mean")
map_rel(last(inp$cases$n_i.s_i$s), "Saving rate s, over the mean")
map_zero(1000 * last(inp$cases$n_i.s_i$n), "Birth rate n, per thousand")
map_rel(inp$K0, "Capital K, over the mean")
map_rel(inp$L0, "Unskilled labour L, over the mean")
map_rel(inp$H0, "Human capital H, over the mean")
map_rel(yr(2000, "Y") / yr(2000, "E"), "Output per head y, over the mean")
par(mar = c(1, 3, 3, 4.5))
image(1, seq(-map_lim, map_lim, length.out = 101), matrix(seq(-map_lim, map_lim, length.out = 101), 1),
      col = map_col, axes = FALSE, xlab = "", ylab = "", main = "value/mean", cex.main = 1.3)
axis(4, log10(c(0.1, 1 / 3, 1, 3, 10)), c("1/10", "1/3", "1", "3", "10"), las = 1, cex.axis = 1.4); box()
invisible(dev.off())

## ---- one variable, rows data and M0-M2, columns 2000, 2023, 2040 ---------------------------
map_eu <- function(v, main) {
  z <- pmin(pmax(log10(v / mean(v)), -map_lim), map_lim)
  plot(geo, col = map_col[round((z + map_lim) / (2 * map_lim) * 100) + 1], border = "white",
       lwd = 0.15, main = main, cex.main = 1.7)
}
title_of <- function(who, when, v) sprintf("%s, %s\nI = %.2f", who, when, moran(v))
grid_fig <- function(file, data2000, data2023, get, runs, key_main) {
  png(file, 1900, 2350, res = 150)
  layout(cbind(matrix(1:12, 4, byrow = TRUE), 13), widths = c(1, 1, 1, 0.34))
  par(mar = c(0.3, 0.3, 3, 0.3))
  map_eu(data2000, title_of("Data", "2000 (t = 0)", data2000))
  map_eu(data2023, title_of("Data", "2023 (t = 23)", data2023))
  plot.new(); text(0.5, 0.5, "Data end in 2023", cex = 1.7, col = "grey40")
  for (m in c("M0", "M1", "M2")) {
    x <- runs[[m]]
    map_eu(get(x, 1), title_of(m, "2000 (t = 0)", get(x, 1)))
    map_eu(get(x, 24), title_of(m, "2023 (t = 23)", get(x, 24)))
    map_eu(get(x, 41), title_of(m, "2040 (t = 40)", get(x, 41)))
  }
  par(mar = c(1, 3, 3, 4.5))
  image(1, seq(-map_lim, map_lim, length.out = 101), matrix(seq(-map_lim, map_lim, length.out = 101), 1),
        col = map_col, axes = FALSE, xlab = "", ylab = "", main = key_main, cex.main = 1.5)
  axis(4, log10(c(0.1, 1 / 3, 1, 3, 10)), c("1/10", "1/3", "1", "3", "10"), las = 1, cex.axis = 1.5); box()
  invisible(dev.off())
}
vars <- list(
  L = list(get = function(x, k) x$piL[, k], d = "L", key = "share/mean"),
  K = list(get = function(x, k) x$piK[, k], d = "K", key = "share/mean"),
  y = list(get = function(x, k) x$y[, k], d = NA,  key = "y/mean"))
for (cs in c("common", "n_i.s_i")) {
  runs <- readRDS(file.path(res_dir, paste0("runs_", cs, ".rds")))
  for (v in names(vars)) {
    d00 <- if (v == "y") yr(2000, "Y") / yr(2000, "E") else yr(2000, vars[[v]]$d)
    d23 <- if (v == "y") yr(2023, "Y") / yr(2023, "E") else yr(2023, vars[[v]]$d)
    grid_fig(file.path(fig_dir, paste0(v, "_", cs, ".png")), d00, d23, vars[[v]]$get, runs, vars[[v]]$key)
  }
}

## ---- change 2000-2023, runs against data, one row per model --------------------------------
runs <- readRDS(file.path(res_dir, "runs_n_i.s_i.rds")); k <- 24   # t = 23, 2023
sh <- function(a, b) log((b / sum(b)) / (a / sum(a)))
shy <- function(Y0, E0, Y1, E1) log((Y1 / E1) / (sum(Y1) / sum(E1))) - log((Y0 / E0) / (sum(Y0) / sum(E0)))   # y relative to the EU, as in compare.R
E0 <- yr(2000, "E"); E1 <- yr(2023, "E")
dat <- list(`Capital shares` = sh(yr(2000, "K"), yr(2023, "K")),
            `Labour shares` = sh(yr(2000, "L"), yr(2023, "L")),
            `Output per head` = shy(yr(2000, "Y"), E0, yr(2023, "Y"), E1))
run_of <- function(x) list(`Capital shares` = sh(x$K[, 1], x$K[, k]), `Labour shares` = sh(x$L[, 1], x$L[, k]),
                           `Output per head` = shy(x$Y[, 1], x$L[, 1] + x$H[, 1], x$Y[, k], x$L[, k] + x$H[, k]))
rng <- lapply(names(dat), function(v) range(dat[[v]], sapply(c("M0", "M1", "M2"), function(m) run_of(runs[[m]])[[v]])))
names(rng) <- names(dat)
png(file.path(fig_dir, "change.png"), 2100, 2100, res = 150)
par(mfrow = c(3, 3), mar = c(4.5, 4.5, 2.5, 1))
for (m in c("M0", "M1", "M2")) { r_all <- run_of(runs[[m]])
  for (v in names(dat)) { d <- dat[[v]]; r <- r_all[[v]]
    plot(d, r, pch = 16, cex = 0.7, col = adjustcolor("black", 0.5), xlim = rng[[v]], ylim = rng[[v]],
         xlab = "data, log change 2000-2023", ylab = paste(m, "log change 2000-2023"), main = paste0(v, ", ", m))
    abline(0, 1, col = "grey50"); abline(h = 0, v = 0, col = "grey85", lty = 3)
    legend("topleft", bty = "n", legend = c(sprintf("R2 = %.2f", 1 - sum((d - r)^2) / sum(d^2)),
                                            sprintf("cor = %.2f", cor(d, r))))
  }
}
invisible(dev.off())
