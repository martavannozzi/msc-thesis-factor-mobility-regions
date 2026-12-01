###############################################################################
##  checks.R  --  Chapter 6: checks of the methods
##
##  1. Moran's test by permutation (moran.mc, 9999 permutations): fundamentals (means
##     2000-2023, as in data.R) and labour, capital, output per head of the data in
##     2000 and 2023 (logs, as in compare.R). Five nearest neighbours.
##  2. Moran's I of the fundamentals with other neighbours: 3, 8, 10 nearest, queen.
##  3. Block bootstrap with 20, 40, 80 blocks: standard errors of the data.
##  4. Percentile and basic 95% intervals of the changes and differences of
##     uncertainty.R (basic = 2 estimate - quantiles, corrects a shift of the draws).
##     A result is significant if both agree, borderline if they disagree.
##  5. Ljung-Box test (lag 5) on the residuals of the ARIMA of runs.R.
##  Reads data/, results/inputs.rds, results/uncertainty.rds. Writes results/checks.txt.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
setwd(file.path(here, ".."))
suppressMessages({library(spdep); library(sf); library(forecast)})
sink("results/checks.txt")
reg <- readRDS("data/regions.rds"); p <- readRDS("data/panel.rds"); ids <- reg$ids; N <- length(ids)
u <- readRDS("results/uncertainty.rds"); inp <- readRDS("results/inputs.rds")
W5 <- nb2listw(knn2nb(knearneigh(reg$cent, k = 5)), style = "W")
yr <- function(y, v) { q <- p[p$YEAR == y, ]; q[[v]][match(ids, q$NUTSCODE)] }
## 1. permutation test
set.seed(1)
g <- reg$geo; cat("1. Permutation test, 9999 permutations (p, I):\n")
for (v in c("A", "s", "n", "K", "L")) { m <- moran.mc(g[[v]], W5, nsim = 9999); cat(" ", v, signif(m$p.value, 2), round(m$statistic, 3), "\n") }
for (y in c(2000, 2023)) for (v in c("L", "K", "y")) { x <- if (v == "y") yr(y, "Y") / yr(y, "E") else yr(y, v)
  m <- moran.mc(log(x), W5, nsim = 9999); cat(" ", y, v, signif(m$p.value, 2), "\n") }
## 4. neighbours
cat("4. Moran's I of fundamentals with other neighbours:\n")
Wq <- nb2listw(poly2nb(g, queen = TRUE), style = "W", zero.policy = TRUE)
for (v in c("A", "s", "n", "K", "L")) cat(" ", v, sapply(c(3, 5, 8, 10), function(k) round(moran.test(g[[v]], nb2listw(knn2nb(knearneigh(reg$cent, k = k)), style = "W"))$estimate[1], 2)),
  " queen", round(moran.test(g[[v]], Wq, zero.policy = TRUE)$estimate[1], 2), " max p", signif(max(sapply(c(3, 8, 10), function(k) moran.test(g[[v]], nb2listw(knn2nb(knearneigh(reg$cent, k = k)), style = "W"))$p.value)), 2), "\n")
## 2. number of blocks
xy <- st_coordinates(reg$cent); Dc <- as.matrix(dist(xy))
W_of <- function(idx) { m <- length(idx); d <- Dc[idx, idx]; d[outer(idx, idx, "==")] <- Inf
  nb <- t(apply(d, 1, function(r) order(r)[1:5])); W <- matrix(0, m, m); W[cbind(rep(1:m, each = 5), as.vector(t(nb)))] <- 1 / 5; W }
mor <- function(W, V) { Z <- sweep(log(V), 2, colMeans(log(V))); colSums(Z * (W %*% Z)) / colSums(Z^2) }
dat <- cbind(L00 = yr(2000, "L"), K00 = yr(2000, "K"), y00 = yr(2000, "Y") / yr(2000, "E"),
             L23 = yr(2023, "L"), K23 = yr(2023, "K"), y23 = yr(2023, "Y") / yr(2023, "E"))
cat("2. Bootstrap SE of data Moran's I by number of blocks (L00 K00 y00 L23 K23 y23):\n")
for (G in c(20, 40, 80)) { set.seed(2026); km <- kmeans(xy, G, nstart = 50, iter.max = 100); bl <- split(1:N, km$cluster)
  B <- t(replicate(500, { idx <- unlist(bl[sample(G, G, TRUE)]); mor(W_of(idx), dat[idx, ]) }))
  ch <- B[, 5:6] - B[, 2:3]
  cat("  G", G, ": se", round(apply(B, 2, sd), 3), " | data change K, y 95%:", round(quantile(ch[, 1], c(.025, .975)), 3), round(quantile(ch[, 2], c(.025, .975)), 3), "\n") }
## 3. basic vs percentile intervals for key differences
sc <- u$sc_comb; I <- u$I_cen
cat("3. Percentile vs basic 95% interval (basic = 2*estimate - quantiles):\n")
chk <- function(lab, d, est) { q <- quantile(d, c(.025, .975)); b <- c(2 * est - q[2], 2 * est - q[1])
  cat(sprintf("  %-28s est %6.3f  pct [%6.3f,%6.3f] %s  basic [%6.3f,%6.3f] %s  mean draws %6.3f\n", lab, est, q[1], q[2],
      ifelse(q[1] > 0 | q[2] < 0, "sig", "no "), b[1], b[2], ifelse(b[1] > 0 | b[2] < 0, "sig", "no "), mean(d))) }
for (cs in c("common", "n_i.s_i")) { for (m in c("M0", "M1", "M2")) for (v in c("L", "K", "y"))
  chk(paste(cs, m, v, "2040-2000"), sc[, "2040", v, m, cs] - sc[, "2000", v, m, cs], I["2040", v, m, cs] - I["2000", v, m, cs])
  for (m in c("M1", "M2")) for (v in c("L", "y")) chk(paste(cs, m, "-M0", v, "2040"), sc[, "2040", v, m, cs] - sc[, "2040", v, "M0", cs], I["2040", v, m, cs] - I["2040", v, "M0", cs]) }
bd <- u$boot_dat; for (v in c("K", "y")) chk(paste("data", v, "2023-2000"), bd[, "2023", v] - bd[, "2000", v], u$I_dat["2023", v] - u$I_dat["2000", v])
## 5. Ljung-Box
lg <- function(q) log(q / (1 - q))
S <- list(s = lg(inp$cases$n_i.s_i$s[, 1:24]), n = inp$cases$n_i.s_i$n[, 1:24], A = log(inp$Ap[, 1:24]), h = lg(inp$hp))
cat("5. Ljung-Box (lag 5) on the ARIMA residuals: series with p < 0.05\n")
for (v in names(S)) { M <- S[[v]]
  pv <- sapply(1:nrow(M), function(r) { m <- auto.arima(ts(M[r, ], start = 2000))
    Box.test(residuals(m), lag = 5, type = "Ljung-Box", fitdf = sum(arimaorder(m)[c(1, 3)]))$p.value })
  cat(" ", v, sum(pv < 0.05), "of", length(pv), "\n") }
sink()
cat(readLines("results/checks.txt"), sep = "\n")
