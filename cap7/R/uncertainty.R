###############################################################################
##  uncertainty.R  --  Chapter 7: are the effects of the counterfactuals real?
##
##  Same block bootstrap as Chapter 6 (cap6/real/R/uncertainty.R):
##  G = 40 blocks of neighbouring regions (k-means on the centroids, seed 2026, so the
##  same blocks), B = 1000 draws of G blocks with replacement. A region drawn twice
##  gives two copies at the same place, never neighbours of each other. No forecast
##  scenarios: the runs stop in 2023, so only the regions are uncertain.
##  On each draw: sd and Moran's I of log y_i in 2023 (t = 23) for the data and every
##  run and model of counterfactual.R, and then
##    effect = run minus base, same model (sd and Moran's I);
##    base minus data, 2023.
##  p-value: twice the share of draws where the difference has the opposite sign.
##  Corrected p-value: the same on the basic draws 2 * estimate - draw. Significant if
##  both are below 0.05, not significant if both are above, borderline if they
##  disagree (rule of Chapter 6, Section sec:cl-design-se).
##  Writes results/uncertainty.rds, pvalues.csv, uncertainty.txt.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
cap6 <- file.path(here, "..", "..", "cap6", "real")         # data, model and grid of Chapter 6
data_dir <- file.path(cap6, "data"); res_dir <- file.path(here, "..", "results")
suppressMessages({library(parallel); library(sf)})

B <- 1000; G <- 40
reg <- readRDS(file.path(data_dir, "regions.rds"))
runs <- readRDS(file.path(res_dir, "runs.rds"))
ef <- readRDS(file.path(res_dir, "effects.rds"))
tab <- read.csv(file.path(res_dir, "counterfactual.csv"))
N <- length(ef$ids); J <- 24; models <- c("M0", "M1", "M2"); rn <- names(runs)

## log y_i relative to the EU in 2023: data, then every run and model
rel <- function(x, k) (x$Y[, k] / (x$L[, k] + x$H[, k])) / (sum(x$Y[, k]) / sum(x$L[, k] + x$H[, k]))
V <- cbind(data = log(ef$y_rel_dat[, 2]), do.call(cbind, lapply(rn, function(r)
  sapply(models, function(m) log(rel(runs[[r]][[m]], J))))))
colnames(V) <- c("data", paste(rep(rn, each = 3), models))
## the same in 2000 (t = 0), for the standard errors of the table
V0 <- cbind(log(ef$y_rel_dat[, 1]), do.call(cbind, lapply(rn, function(r)
  sapply(models, function(m) log(rel(runs[[r]][[m]], 1))))))
colnames(V0) <- paste(colnames(V), "2000"); V <- cbind(V, V0)

## Moran's I with copies, as in Chapter 6
xy <- st_coordinates(reg$cent); Dc <- as.matrix(dist(xy))
W_of <- function(idx) {
  m <- length(idx); d <- Dc[idx, idx]; d[outer(idx, idx, "==")] <- Inf
  nb <- t(apply(d, 1, function(r) order(r)[1:5]))
  W <- matrix(0, m, m); W[cbind(rep(1:m, each = 5), as.vector(t(nb)))] <- 1 / 5; W
}
stat <- function(W, Z) { Z <- sweep(Z, 2, colMeans(Z))
  rbind(sd = apply(Z, 2, sd), moran = colSums(Z * (W %*% Z)) / colSums(Z^2)) }
est <- stat(W_of(1:N), V)
## check: the same numbers as counterfactual.R
chk <- tab[tab$year == 2023 & tab$run == "A" & tab$model == "M1", ]
stopifnot(abs(est["sd", "A M1"] - chk$sd) < 1e-10, abs(est["moran", "A M1"] - chk$moran) < 1e-10)

set.seed(2026)
km <- kmeans(xy, centers = G, nstart = 50, iter.max = 100)
blocks <- split(seq_len(N), km$cluster)
draws <- lapply(seq_len(B), function(b) unlist(blocks[sample(G, G, replace = TRUE)], use.names = FALSE))
bt <- simplify2array(mclapply(draws, function(idx) stat(W_of(idx), V[idx, ]), mc.cores = max(1, detectCores() - 1)))
## bt: 2 x columns x B

## differences to test, estimate and draws
p_pct <- function(d) 2 * min(mean(d <= 0), mean(d >= 0))
p_bas <- function(d, e) { b <- 2 * e - d; 2 * min(mean(b <= 0), mean(b >= 0)) }
out <- NULL
add <- function(run, model, what, a, b) for (s in c("sd", "moran")) {
  d <- bt[s, a, ] - bt[s, b, ]; e <- est[s, a] - est[s, b]
  out <<- rbind(out, data.frame(run = run, model = model, what = what, stat = s, est = e, se = sd(d),
    lo = unname(quantile(d, 0.025)), hi = unname(quantile(d, 0.975)), p_pct = p_pct(d), p_basic = p_bas(d, e)))
}
for (r in rn[-1]) for (m in models) add(r, m, "run minus base", paste(r, m), paste("base", m))
for (m in models) add("base", m, "base minus data", paste("base", m), "data")
out$class <- ifelse(out$p_pct < 0.05 & out$p_basic < 0.05, "significant",
                    ifelse(out$p_pct >= 0.05 & out$p_basic >= 0.05, "not", "borderline"))
write.csv(transform(out, est = round(est, 4), se = round(se, 4), lo = round(lo, 4), hi = round(hi, 4),
                    p_pct = round(p_pct, 3), p_basic = round(p_basic, 3)), file.path(res_dir, "pvalues.csv"), row.names = FALSE)
se_lev <- apply(bt, 1:2, sd)
saveRDS(list(est = est, bt = bt, se = se_lev, tests = out, blocks = blocks), file.path(res_dir, "uncertainty.rds"))

sink(file.path(res_dir, "uncertainty.txt"))
cat("Block bootstrap, G =", G, "blocks, B =", B, "draws. log y_i relative to the EU, 2023 (and 2000: columns ending in 2000)\n\n")
cat("Estimate and standard error of sd and Moran's I\n")
print(round(rbind(est, se = se_lev), 3))
cat("\nTests (p_pct: share of draws of opposite sign, times 2; p_basic: the corrected p-value)\n")
print(format(out, digits = 3), row.names = FALSE)
sink()
cat(readLines(file.path(res_dir, "uncertainty.txt")), sep = "\n")
