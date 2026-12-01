###############################################################################
##  distance.R  --  Chapter 6, Section 6.2: the distance matrix D between the regions
##
##  Each region is its centroid (data.R). d_ij is the distance in a straight line
##  between the centroids, in units of 100 km, d_ij = max(km / 100, 1): the closest
##  distance is one, as eq:dist requires, and regions within 100 km count as
##  neighbours at distance one, as adjacent cells on the grid of grid.R.
##  Writes data/D.rds, results/distance.txt, figures/distance.png
###############################################################################
suppressMessages(library(sf))
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
data_dir <- file.path(here, "..", "data")
res_dir  <- file.path(here, "..", "results")
fig_dir  <- file.path(here, "..", "figures")
dir.create(fig_dir, showWarnings = FALSE)

reg <- readRDS(file.path(data_dir, "regions.rds"))
ids <- reg$ids; N <- length(ids)

km <- as.matrix(dist(st_coordinates(reg$cent))) / 1000   # EPSG 3035: metres
dimnames(km) <- list(ids, ids)
off <- row(km) != col(km)
D <- pmax(km / 100, 1); D[!off] <- 0
stopifnot(isSymmetric(unname(D)), min(D[off]) == 1)
saveRDS(list(D = D, km = km), file.path(data_dir, "D.rds"))

## ---- numbers --------------------------------------------------------------------------
closest <- apply(km + diag(Inf, N), 1, min)
w2 <- D[off]^(-2)
sink(file.path(res_dir, "distance.txt"))
cat("Regions:", N, "; pairs:", sum(off) / 2, "\n")
cat("Km between centroids: min", round(min(km[off]), 1), " median", round(median(km[off])),
    " max", round(max(km[off])), "\n")
cat("Closest region, km: median", round(median(closest)), " max", round(max(closest)),
    "(", ids[which.max(closest)], ")\n")
cat("Pairs within 100 km:", sum(km[off] <= 100) / 2, "; regions with one:", sum(closest <= 100), "\n")
cat("Tuscany (ITI1) - Lombardy (ITC4):", round(km["ITI1", "ITC4"]), "km, d =", round(D["ITI1", "ITC4"], 2), "\n")
cat("d_ij: median", round(median(D[off]), 1), " max", round(max(D[off]), 1), "\n")
cat("mu = 2: pairs with d^-2 below 1/10:", round(mean(w2 < 0.1), 3), "; below 1/100:", round(mean(w2 < 0.01), 3),
    "; closest region, median d^-2", round(median(pmax(closest / 100, 1)^(-2)), 3), "\n")
sink()
cat(readLines(file.path(res_dir, "distance.txt")), sep = "\n")

## ---- figure: km from Tuscany and all pairs ---------------------------------------------
pal <- hcl.colors(9, "YlGnBu", rev = TRUE)
brk <- c(0, 100, 250, 500, 750, 1000, 1500, 2000, 3000, Inf)
png(file.path(fig_dir, "distance.png"), 1900, 760, res = 150)
layout(matrix(1:3, 1), widths = c(1.05, 0.22, 1))
par(mar = c(1, 1, 3, 1))
plot(st_geometry(reg$geo), col = pal[cut(km["ITI1", ], brk, include.lowest = TRUE)], border = "white",
     lwd = 0.3, main = "Km from the centroid of Tuscany")
plot(reg$cent, add = TRUE, pch = 16, cex = 0.25, col = "grey30")
plot(reg$cent[ids == "ITI1"], add = TRUE, pch = 21, bg = "#d1495b", cex = 1.4)
par(mar = c(1, 0, 3, 3.5))
image(1, seq_along(pal), matrix(seq_along(pal), 1), col = pal, axes = FALSE, xlab = "", ylab = "",
      main = "km")
axis(4, seq_along(pal), c("0-100", "100-250", "250-500", "500-750", "750-1000", "1000-1500",
                          "1500-2000", "2000-3000", "3000+"), las = 1, cex.axis = 0.75); box()
par(mar = c(5, 5, 3, 1))
hist(km[off & upper.tri(km)], breaks = 40, col = "#a6cee3", border = "white",
     main = "Km between centroids, all pairs", xlab = "km", ylab = "pairs")
abline(v = median(km[off]), col = "#d1495b", lwd = 2)
invisible(dev.off())
