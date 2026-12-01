###############################################################################
##  grid.R  --  fixed position of the N = 225 regions on a 15 x 15 grid
##
##  Region i sits in column (i-1) %% 15 + 1 and row (i-1) %/% 15 + 1. The model of
##  Chapter 2 has no distance, so in Chapter 3 the position plays no role and only
##  draws the maps. The simulations of Chapter 5 use the same positions to build the
##  distance matrix D of Chapter 4, so that the maps of the two chapters compare region
##  by region.
##
##  share_map(): maps of shares, colour = log10(N pi_i), the share relative to the
##  mean share 1/N. The scale is fixed (1/10 to 10 times the mean, values beyond take the end
##  colour), the same in every simulation. moran(): Moran's I with rook neighbours, about 0 when the map has no
##  spatial pattern, positive when similar regions sit next to each other.
###############################################################################
side <- 15
xy <- cbind(col = (seq_len(side^2) - 1) %% side + 1, row = (seq_len(side^2) - 1) %/% side + 1)

map_lim <- 1; map_col <- hcl.colors(101, "RdBu", rev = TRUE)
map_one <- function(v, main) {                    # v: shares of the N regions
  z <- pmin(pmax(log10(length(v) * v), -map_lim), map_lim)
  image(1:side, 1:side, matrix(z, side, side), zlim = c(-map_lim, map_lim), col = map_col,
        asp = 1, axes = FALSE, xlab = "", ylab = "", main = main)
  box() }
map_key <- function() {                           # colour key, log10(N pi_i)
  at <- c(0.1, 1 / 3, 1, 3, 10)
  image(1, seq(-map_lim, map_lim, length.out = 101), matrix(seq(-map_lim, map_lim, length.out = 101), 1),
        col = map_col, axes = FALSE, xlab = "", ylab = "", main = "N pi_i")
  axis(4, log10(at), c("1/10", "1/3", "1", "3", "10"), las = 1); box() }
## maps: named list of share vectors, one panel each, then the key. Default: one row.
## lay, widths: a layout() matrix whose last panel is the key, for maps on two rows
share_map <- function(file, maps, w = 1650, h = 560, r = 120,
                      lay = matrix(seq_len(length(maps) + 1), 1), widths = c(rep(1, length(maps)), 0.25)) {
  png(file, w, h, res = r)
  layout(lay, widths = widths)
  par(mar = c(1, 1, 3, 1))
  for (k in seq_along(maps)) map_one(maps[[k]], names(maps)[k])
  par(mar = c(1, 1, 3, 4)); map_key()
  invisible(dev.off()) }

## Moran's I of log v, rook neighbours (up, down, left, right) on the grid
nb <- abs(outer(xy[, 1], xy[, 1], "-")) + abs(outer(xy[, 2], xy[, 2], "-")) == 1
moran <- function(v) { z <- log(v) - mean(log(v))
  length(z) / sum(nb) * sum(nb * outer(z, z)) / sum(z^2) }
