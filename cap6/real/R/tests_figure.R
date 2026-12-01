###############################################################################
##  tests_figure.R  --  Chapter 6: the tests of Moran's I in one figure
##
##  One row for each comparison of the text: change of Moran's I from 2000 to 2023 in
##  the data, from 2000 to 2040 in M0, M1, M2, and the differences M1 - M0 and M2 - M0
##  in 2040. Point: the estimate; bar: the middle 95% of the draws of uncertainty.R.
##  Colour: the case (blue common rates, red saving and birth rates of the data).
##  Shape: filled circle = significant (both p-values < 0.05), cross =
##  borderline, open circle = not significant (pvalues.csv). Columns: labour, capital, output
##  per head, with Moran's I of the data in 2000 in the title. Writes figures/tests.png.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
res_dir <- file.path(here, "..", "results"); fig_dir <- file.path(here, "..", "figures")
u <- readRDS(file.path(res_dir, "uncertainty.rds")); pv <- read.csv(file.path(res_dir, "pvalues.csv"))
sc <- u$sc_comb; I <- u$I_cen; bd <- u$boot_dat
col_case <- c(common = "#1b6ca8", n_i.s_i = "#d1495b")
rows <- c("Data, 2000 to 2023", "M0, 2000 to 2040", "M1, 2000 to 2040", "M2, 2000 to 2040",
          "M1 minus M0, 2040", "M2 minus M0, 2040")
one <- function(v, row, cs) {                      # estimate, 95% of the draws, class
  if (row == 1) { d <- bd[, "2023", v] - bd[, "2000", v]; est <- u$I_dat["2023", v] - u$I_dat["2000", v]
    lab <- paste("data", v, "2023-2000") }
  else if (row <= 4) { m <- c("M0", "M1", "M2")[row - 1]
    d <- sc[, "2040", v, m, cs] - sc[, "2000", v, m, cs]; est <- I["2040", v, m, cs] - I["2000", v, m, cs]
    lab <- paste(cs, v, m, "2040-2000") }
  else { m <- c("M1", "M2")[row - 4]
    d <- sc[, "2040", v, m, cs] - sc[, "2040", v, "M0", cs]; est <- I["2040", v, m, cs] - I["2040", v, "M0", cs]
    lab <- paste(cs, v, m, "-M0 2040") }
  cl <- pv$class[trimws(pv$test) == lab]; stopifnot(length(cl) == 1)
  c(est = est, lo = unname(quantile(d, 0.025)), hi = unname(quantile(d, 0.975)), cls = cl)
}
pch_of <- c(significant = 19, borderline = 4, not = 1)
png(file.path(fig_dir, "tests.png"), 2100, 950, res = 150)
par(mfrow = c(1, 3), mar = c(4.5, 1, 3, 1), oma = c(3.5, 12, 0, 0))
vars <- c(L = "Labour shares", K = "Capital shares", y = "Output per head")
for (v in names(vars)) {
  pts <- lapply(seq_along(rows), function(r) if (r == 1) list(one(v, 1, NA)) else
    lapply(c("common", "n_i.s_i"), function(cs) one(v, r, cs)))
  xr <- range(unlist(lapply(pts, function(p) sapply(p, function(z) as.numeric(z[c("lo", "hi")])))), 0)
  plot(NA, xlim = xr, ylim = c(length(rows) + 0.5, 0.5), yaxt = "n", xlab = "change of Moran's I",
       ylab = "", main = sprintf("%s, %.2f in 2000", vars[v], u$I_dat["2000", v]), cex.main = 1.5, cex.lab = 1.3, cex.axis = 1.2)
  abline(v = 0, col = "grey40", lwd = 1.5); abline(h = 4.5, col = "grey85", lty = 3)
  if (v == "L") axis(2, at = seq_along(rows), labels = rows, las = 1, tick = FALSE, cex.axis = 1.3, outer = FALSE, line = -0.5)
  for (r in seq_along(rows)) for (k in seq_along(pts[[r]])) {
    z <- pts[[r]][[k]]; e <- as.numeric(z[c("est", "lo", "hi")])
    y <- if (r == 1) r else r + c(-0.15, 0.15)[k]
    cc <- if (r == 1) "black" else col_case[k]
    segments(e[2], y, e[3], y, col = cc, lwd = 2)
    points(e[1], y, pch = pch_of[[z[["cls"]]]], col = cc, cex = 2.5, lwd = 2.5)
  }
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
legend("bottom", ncol = 6, bty = "n", cex = 1.2, text.width = c(0.13, 0.17, 0.08, 0.1, 0.1, 0.12),
       legend = c("common rates", "saving and birth rates", "data", "significant", "borderline", "not significant"),
       col = c(col_case, "black", "grey30", "grey30", "grey30"), lwd = c(2, 2, 2, NA, NA, NA),
       pch = c(NA, NA, NA, 19, 4, 1), pt.cex = 2, pt.lwd = 2.5)
invisible(dev.off())
