###############################################################################
##  figures.R  --  Chapter 7: figures of the counterfactuals
##
##  Runs nothing. Reads results/runs.rds, effects.rds, pvalues.csv (counterfactual.R,
##  uncertainty.R) and the data, and draws:
##    path.png     sd of log y_i, 2000-2023, one panel per model: data, base and the
##                 five counterfactuals;
##    density.png  distribution of log y_i relative to the EU in 2023: rows M0, M1, M2,
##                 columns s, n, A, h, all at the EU value; grey the data, black the base
##                 run, red the counterfactual;
##    maps.png     region by region in 2023, y_i relative to the EU in the counterfactual
##                 over the same in base: rows M0, M1, M2, columns s, n, A, h, all;
##                 red richer than in base, blue poorer, scale 1/2 to 2;
##    tests.png    effect on sd and on Moran's I in 2023 (run minus base), point and
##                 middle 95% of the block draws; filled circle significant, cross
##                 borderline, open circle not significant.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
cap6 <- file.path(here, "..", "..", "cap6", "real")         # data, model and grid of Chapter 6
data_dir <- file.path(cap6, "data"); res_dir <- file.path(here, "..", "results")
fig_dir <- file.path(here, "..", "figures")
source(file.path(cap6, "R", "grid.R"))                          # map_col
suppressMessages(library(sf))

reg <- readRDS(file.path(data_dir, "regions.rds")); geo <- st_geometry(reg$geo)
panel <- readRDS(file.path(data_dir, "panel.rds"))
runs <- readRDS(file.path(res_dir, "runs.rds")); ef <- readRDS(file.path(res_dir, "effects.rds"))
pv <- read.csv(file.path(res_dir, "pvalues.csv"))
ids <- ef$ids; years <- 2000:2023; J <- length(years); models <- c("M0", "M1", "M2")
mod_lab <- c(M0 = "M0, no distance", M1 = "M1, friction", M2 = "M2, loss")
cf <- c(s = "Saving rate", n = "Birth rate", A = "Technology", h = "Share with a degree", all = "All four")
cf_col <- c(s = "#1b6ca8", n = "#2a9d8f", A = "#d1495b", h = "#e09f3e", all = "#7b4f9d")
rel <- function(x, k) (x$Y[, k] / (x$L[, k] + x$H[, k])) / (sum(x$Y[, k]) / sum(x$L[, k] + x$H[, k]))
yr <- function(y, v) { p <- panel[panel$YEAR == y, ]; p[[v]][match(ids, p$NUTSCODE)] }
sd_dat <- sapply(years, function(y) sd(log(yr(y, "Y") / yr(y, "E"))))

## ---- path of the spread ---------------------------------------------------------------
png(file.path(fig_dir, "path.png"), 2100, 760, res = 150)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2.5, 1), oma = c(4.5, 0, 0, 0))
yl <- c(0, max(sd_dat, sapply(runs, function(r) sapply(r, function(x) sapply(1:J, function(k) sd(log(rel(x, k))))))))
for (m in models) {
  plot(years, sd_dat, pch = 16, col = "grey50", ylim = yl, xlab = "year", ylab = "sd of log y", main = mod_lab[m],
       cex.main = 1.5, cex.lab = 1.3, cex.axis = 1.2)
  lines(years, sapply(1:J, function(k) sd(log(rel(runs$base[[m]], k)))), lwd = 2.5)
  for (r in names(cf)) lines(years, sapply(1:J, function(k) sd(log(rel(runs[[r]][[m]], k)))), lwd = 2, col = cf_col[r])
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("bottom", ncol = 4, bty = "n", cex = 1.2, legend = c("data", "base", paste(cf, "at the EU value")[1:4], cf[["all"]]),
       col = c("grey50", "black", cf_col), pch = c(16, rep(NA, 6)), lwd = c(NA, 2.5, rep(2, 5)))
invisible(dev.off())

## ---- distributions in 2023 ------------------------------------------------------------
ld <- log(ef$y_rel_dat[, 2]); bw <- bw.nrd0(ld)
dens <- function(v) density(v, bw = bw, from = -1.5, to = 1.5)
ymax <- max(sapply(c(list(ld), unlist(lapply(runs, function(r) lapply(r, function(x) log(rel(x, J)))), recursive = FALSE)),
                   function(v) max(dens(v)$y)))
png(file.path(fig_dir, "density.png"), 2300, 1450, res = 150)
par(mfrow = c(3, 5), mar = c(3.5, 3.5, 3, 0.8), oma = c(3, 0, 0, 0))
for (m in models) for (r in names(cf)) {
  d0 <- dens(ld); db <- dens(log(rel(runs$base[[m]], J))); dc <- dens(log(rel(runs[[r]][[m]], J)))
  plot(d0, type = "n", ylim = c(0, ymax), main = paste0(cf[r], ", ", m), xlab = "", ylab = "", cex.main = 1.4)
  polygon(c(d0$x, rev(d0$x)), c(d0$y, 0 * d0$y), col = "grey85", border = NA)
  lines(db, lwd = 2); lines(dc, lwd = 2, col = "#d1495b")
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("bottom", ncol = 3, bty = "n", cex = 1.3, legend = c("data 2023", "base run", "at the EU value"),
       col = c("grey85", "black", "#d1495b"), lwd = c(10, 2, 2))
invisible(dev.off())

## ---- maps of the effect ---------------------------------------------------------------
lim <- log10(2)
map_eff <- function(e, main) {                      # e: log of the ratio to base
  z <- pmin(pmax(e / log(10), -lim), lim)
  plot(geo, col = map_col[round((z + lim) / (2 * lim) * 100) + 1], border = "white", lwd = 0.15,
       main = main, cex.main = 1.5)
}
png(file.path(fig_dir, "maps.png"), 2700, 1750, res = 150)
layout(cbind(matrix(1:15, 3, byrow = TRUE), 16), widths = c(rep(1, 5), 0.3))
par(mar = c(0.3, 0.3, 3, 0.3))
for (m in models) for (r in names(cf)) map_eff(ef$eff[[r]][, m], paste0(cf[r], ", ", m))
par(mar = c(1, 3, 3, 4.5))
image(1, seq(-lim, lim, length.out = 101), matrix(seq(-lim, lim, length.out = 101), 1), col = map_col,
      axes = FALSE, xlab = "", ylab = "", main = "run/base", cex.main = 1.4)
axis(4, log10(c(1 / 2, 2 / 3, 1, 3 / 2, 2)), c("1/2", "2/3", "1", "3/2", "2"), las = 1, cex.axis = 1.4); box()
invisible(dev.off())

## ---- tests ----------------------------------------------------------------------------
pch_of <- c(significant = 19, borderline = 4, not = 1)
mod_col <- c(M0 = "black", M1 = "#1b6ca8", M2 = "#d1495b")
png(file.path(fig_dir, "tests.png"), 2000, 900, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 1, 3, 1), oma = c(3.5, 12, 0, 0))
for (s in c("sd", "moran")) {
  q <- pv[pv$stat == s & pv$what == "run minus base", ]
  plot(NA, xlim = range(q$lo, q$hi, 0), ylim = c(length(cf) + 0.5, 0.5), yaxt = "n",
       xlab = if (s == "sd") "change of sd of log y" else "change of Moran's I", ylab = "",
       main = if (s == "sd") "Spread of output per head" else "Clustering of output per head",
       cex.main = 1.5, cex.lab = 1.3, cex.axis = 1.2)
  abline(v = 0, col = "grey40", lwd = 1.5)
  if (s == "sd") axis(2, at = seq_along(cf), labels = cf,
                      las = 1, tick = FALSE, cex.axis = 1.2, line = -0.5)
  for (k in seq_along(cf)) for (j in seq_along(models)) {
    z <- q[q$run == names(cf)[k] & q$model == models[j], ]; y <- k + c(-0.22, 0, 0.22)[j]
    segments(z$lo, y, z$hi, y, col = mod_col[j], lwd = 2)
    points(z$est, y, pch = pch_of[[z$class]], col = mod_col[j], cex = 2.2, lwd = 2.5)
  }
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("bottom", ncol = 6, bty = "n", cex = 1.2, legend = c(models, "significant", "borderline", "not significant"),
       col = c(mod_col, rep("grey30", 3)), lwd = c(2, 2, 2, NA, NA, NA), pch = c(NA, NA, NA, 19, 4, 1),
       pt.cex = 2, pt.lwd = 2.5)
invisible(dev.off())
