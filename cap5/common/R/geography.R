###############################################################################
##  geography.R  --  the distance matrix D of Chapter 5 and its summary
##
##  The N = 225 regions sit on the 15 x 15 grid of grid.R. d_ij is the Euclidean
##  distance between the centres of the cells, so neighbours on a side are at
##  distance one, the smallest distance, as Assumption ass:dist asks. The factor
##  that reaches region i from region j is d_ij^(-mu_L) for labour and
##  d_ij^(-mu_K) for capital: the friction of Section 4.2 scales the flow by it,
##  the loss of Section 4.3 lets only this fraction arrive. Here mu is the common
##  value mu_L = mu_K.
##
##  Output: figures/geography.png and results/geography.txt, the numbers quoted
##  in Section 5.1.
###############################################################################
here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                 error = function(e) dirname(normalizePath(sub("--file=", "",
                   grep("--file=", commandArgs(FALSE), value = TRUE)))))
fig_dir <- file.path(here, "..", "figures"); res_dir <- file.path(here, "..", "results")
source(file.path(here, "..", "..", "..", "grid.R"))      # positions xy of the regions

N <- nrow(xy)
D <- as.matrix(dist(xy))                                 # Euclidean distance, d_ii = 0
od <- D[upper.tri(D)]                                    # the N(N-1)/2 pairs
mu_grid <- c(1, 2)                                       # mu_L = mu_K = mu; mu = 2 is the base case

## ---- figure ----------------------------------------------------------------------
png(file.path(fig_dir, "geography.png"), 1650, 560, res = 120)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
hist(od, breaks = 40, col = "#9ecae1", border = "white", main = "Distances between pairs",
     xlab = expression(d[ij]), ylab = "pairs")
dd <- seq(1, max(od), length.out = 400)
plot(dd, dd^(-2), type = "l", lwd = 2, col = "#1b6ca8", ylim = c(0, 1), main = "Factor of distance",
     xlab = expression(d[ij]), ylab = expression(d[ij]^{-mu[L]}))
lines(dd, dd^(-1), lwd = 2, col = "#2a9d8f")
legend("topright", c("exponent 2", "exponent 1"), lwd = 2,
       col = c("#1b6ca8", "#2a9d8f"), bty = "n")
c0 <- which(xy[, 1] == 8 & xy[, 2] == 8)                 # the central region
z <- ifelse(D[c0, ] == 0, 1, D[c0, ]^(-2))
image(1:side, 1:side, matrix(z, side, side), col = hcl.colors(100, "Blues 3", rev = TRUE),
      zlim = c(0, 1), asp = 1, axes = FALSE, xlab = "", ylab = "",
      main = expression(d[ij]^{-2} ~ "from the central region"))
box()
invisible(dev.off())

## ---- summary --------------------------------------------------------------------
sink(file.path(res_dir, "geography.txt"))
cat("regions N:", N, "  pairs:", length(od), "\n")
cat("distance: min", min(od), " max", round(max(od), 2), " mean", round(mean(od), 2),
    " median", round(median(od), 2), "\n")
cat("pairs at distance 1:", sum(od == 1), " share", round(mean(od == 1), 4), "\n")
for (mu in mu_grid) {
  r <- od^(-mu)
  cat("mu =", mu, ": mean d^-mu", round(mean(r), 4),
      " | share of pairs where less than 50% arrives", round(mean(r < 0.5), 3),
      " less than 10%", round(mean(r < 0.1), 3), " less than 1%", round(mean(r < 0.01), 3),
      " | d_max^-mu", signif(max(od)^(-mu), 3), "\n")
}
sink()
cat(readLines(file.path(res_dir, "geography.txt")), sep = "\n")
