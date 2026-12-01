###############################################################################
##  counterfactual.R  --  Chapter 7: how much the differences between regions matter
##
##  In-sample counterfactuals, 2000-2023. Same models, solver, parameters and data as
##  Chapter 6 (cap6/real, runs.R): its model_distance.R, grid.R and data/,
##  read from there, mu_L = mu_K = 2, phi_K = 0.02, phi_L = 0.2, alpha, beta, delta of
##  data/regions.rds, K_i(0) and L_i(0) of 2000, units of runs.R. No forecast: the runs
##  stop at t = 23, 2023, the last year of data.
##
##  Runs, each with M0, M1, M2:
##    base  every fundamental of the data, year by year: s_i, n^L_i, A_i, H_i
##          (= the case n_i.s_i of Chapter 6 up to 2023, checked below);
##    s     as base, but every region has the saving rate of the EU of each year;
##    n     as base, but every region has the birth rate of the EU of each year;
##    A     as base, but every region has the technology of the EU of each year;
##    h     as base, but every region has the share of workers with a degree of the EU
##          of each year: H_i(t) = h_EU(t) E_i(t), with E_i(t) = L_i(t) + H_i(t) the
##          workers of the data, and L_i(0) = E_i(2000) - H_i(0), so each region keeps
##          its workers of 2000 and only their split changes;
##    all   the four together.
##  The value of the EU is that of the EU as one region:
##    s = sum I / sum Y (current prices), n = sum natural change / sum population,
##    h = sum H / sum E, A = sum Y / ((sum K)^alpha (sum L)^beta (sum H)^gamma).
##  Measures, in 2000 (t = 0) and 2023 (t = 23), on output per head y_i = Y_i/(L_i + H_i):
##    sd: standard deviation of log y_i (the spread of the distribution);
##    moran: Moran's I of log y_i, five nearest centroids (as in Chapter 6);
##    effect of a fundamental: run minus base, in sd and in Moran's I;
##    region by region: log of y_i relative to the EU mean in the run over the same in base.
##  The data: y_i = Y_i/E_i of 2000 and 2023.
##  Writes results/runs.rds (the runs), effects.rds (effects region by region), counterfactual.csv,
##  counterfactual.txt.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
cap6 <- file.path(here, "..", "..", "cap6", "real")         # data, model and grid of Chapter 6
data_dir <- file.path(cap6, "data"); res_dir <- file.path(here, "..", "results")
source(file.path(cap6, "R", "grid.R"))
source(file.path(cap6, "R", "model_distance.R"))
suppressMessages({library(parallel); library(spdep)})

## ---- inputs, as in runs.R of Chapter 6 ------------------------------------------------
reg <- readRDS(file.path(data_dir, "regions.rds"))
panel <- readRDS(file.path(data_dir, "panel.rds"))
D <- readRDS(file.path(data_dir, "D.rds"))$D
ids <- reg$ids; N <- length(ids)
alpha <- reg$alpha; beta <- reg$beta; gamma <- 1 - alpha - beta; delta <- reg$delta
years <- 2000:2023; J <- length(years); T_end <- J - 1          # t = 23 is 2023
mat <- function(v) sapply(years, function(y) { p <- panel[panel$YEAR == y, ]; unname(p[[v]][match(ids, p$NUTSCODE)]) })
uY <- mean(mat("Y")[, 1]); uE <- mean(mat("E")[, 1])
Kp <- mat("K") / uY; Lp <- mat("L") / uE; Hp <- mat("H") / uE; Yp <- mat("Y") / uY
Ap <- Yp / (Kp^alpha * Lp^beta * Hp^gamma)
Ep <- Lp + Hp
stopifnot(max(abs(Ep - mat("E") / uE)) < 1e-8)                  # E = L + H in the data
K0 <- Kp[, 1]; L0 <- Lp[, 1]
sp <- mat("s"); np <- mat("n")

## ---- the EU as one region, year by year -----------------------------------------------
eu <- function(a, b) sapply(years, function(y) { p <- panel[panel$YEAR == y, ]; sum(p[[a]]) / sum(p[[b]]) })
s_eu <- eu("I", "Ynom"); n_eu <- eu("N", "P"); h_eu <- colSums(Hp) / colSums(Ep)
A_eu <- colSums(Yp) / (colSums(Kp)^alpha * colSums(Lp)^beta * colSums(Hp)^gamma)
row_of <- function(v) matrix(v, N, J, byrow = TRUE)
H_cf <- sweep(Ep, 2, h_eu, "*")

## ---- the six runs ---------------------------------------------------------------------
base <- list(s = sp, n = np, A = Ap, H = Hp, L0 = L0)
runs_in <- list(base = base,
                s = modifyList(base, list(s = row_of(s_eu))),
                n = modifyList(base, list(n = row_of(n_eu))),
                A = modifyList(base, list(A = row_of(A_eu))),
                h = modifyList(base, list(H = H_cf, L0 = Ep[, 1] - H_cf[, 1])),
                all = list(s = row_of(s_eu), n = row_of(n_eu), A = row_of(A_eu), H = H_cf, L0 = Ep[, 1] - H_cf[, 1]))
models <- c("M0", "M1", "M2")
f_runs <- file.path(res_dir, "runs.rds")
if (!file.exists(f_runs)) {
  t0 <- Sys.time()
  jobs <- expand.grid(m = models, r = names(runs_in), stringsAsFactors = FALSE)
  out <- mclapply(seq_len(nrow(jobs)), function(k) { x <- runs_in[[jobs$r[k]]]
    run_T(T_end, jobs$m[k], mu = 2, s = x$s, n = x$n, gA = 0, Ap = x$A, Hp = x$H, L0. = x$L0) },
    mc.cores = min(6, detectCores()))
  stopifnot(all(sapply(out, is.list)))                          # a failed run returns an error
  runs <- lapply(setNames(names(runs_in), names(runs_in)), function(r)
    setNames(out[jobs$r == r], models))
  saveRDS(runs, f_runs)
  cat("runs done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
}
runs <- readRDS(f_runs)

## check: the base run is the case n_i.s_i of Chapter 6 up to 2023 (if its runs are there)
f6 <- Sys.getenv("CAP6_RUNS", file.path(cap6, "results", "runs_n_i.s_i.rds"))
if (file.exists(f6)) { r6 <- readRDS(f6)
  gap6 <- max(sapply(models, function(m) max(abs(log(runs$base[[m]]$y / r6[[m]]$y[, 1:J])))))
  stopifnot(gap6 < 1e-8); cat("base = Chapter 6, n_i.s_i, up to 2023: largest gap", signif(gap6, 2), "\n")
}
## check: at t = 0 the base run has the output per head of the data
y_dat <- cbind(Yp[, 1] / Ep[, 1], Yp[, J] / Ep[, J])
stopifnot(max(abs(log(runs$base$M0$y[, 1] / y_dat[, 1]))) < 1e-8)

## ---- measures -------------------------------------------------------------------------
Wm <- listw2mat(nb2listw(knn2nb(knearneigh(reg$cent, k = 5)), style = "W"))
moran <- function(v) { z <- log(v) - mean(log(v)); sum(Wm * outer(z, z)) / sum(z^2) }
rel <- function(x, k) (x$Y[, k] / (x$L[, k] + x$H[, k])) / (sum(x$Y[, k]) / sum(x$L[, k] + x$H[, k]))
y_rel_dat <- sweep(y_dat, 2, c(sum(Yp[, 1]) / sum(Ep[, 1]), sum(Yp[, J]) / sum(Ep[, J])), "/")
k_of <- c(`2000` = 1, `2023` = J)
tab <- rbind(
  data.frame(run = "data", model = "data", year = c(2000, 2023), sd = apply(log(y_rel_dat), 2, sd),
             moran = apply(y_rel_dat, 2, moran), row.names = NULL),
  do.call(rbind, lapply(names(runs), function(r) do.call(rbind, lapply(models, function(m)
    data.frame(run = r, model = m, year = c(2000, 2023),
               sd = sapply(k_of, function(k) sd(log(rel(runs[[r]][[m]], k)))),
               moran = sapply(k_of, function(k) moran(rel(runs[[r]][[m]], k))), row.names = NULL))))))
base_of <- function(m, yr) tab[tab$run == "base" & tab$model == m & tab$year == yr, ]
tab$d_sd <- tab$d_moran <- NA
for (i in which(tab$run != "data")) { b <- base_of(tab$model[i], tab$year[i])
  tab$d_sd[i] <- tab$sd[i] - b$sd; tab$d_moran[i] <- tab$moran[i] - b$moran }
tab$var_share <- NA
tab$var_share[tab$run != "data"] <- with(tab[tab$run != "data", ],
  1 - sd^2 / mapply(function(m, yr) base_of(m, yr)$sd^2, model, year))
write.csv(tab, file.path(res_dir, "counterfactual.csv"), row.names = FALSE)

## region by region in 2023: log of y relative to the EU in the run over the same in base
eff <- lapply(setNames(names(runs)[-1], names(runs)[-1]), function(r)
  sapply(models, function(m) log(rel(runs[[r]][[m]], J) / rel(runs$base[[m]], J))))
## who loses and who gains: correlation of the effect with the gap of the region from the
## EU, mean over 2000-2023 (s, n, h in levels, A in logs)
gap_of <- list(s = rowMeans(sp - row_of(s_eu)), n = rowMeans(np - row_of(n_eu)),
               A = rowMeans(log(Ap / row_of(A_eu))), h = rowMeans(Hp / Ep - row_of(h_eu)))
cor_gap <- t(sapply(names(gap_of), function(r) apply(eff[[r]], 2, cor, gap_of[[r]])))
## largest effects, M0, and regions with an effect beyond a factor of two
top <- lapply(names(eff), function(r) { e <- eff[[r]][, "M0"]; o <- order(e)
  data.frame(run = r, lose = paste(ids[o[1:3]], round(e[o[1:3]], 2), collapse = " "),
             gain = paste(ids[rev(o)[1:3]], round(e[rev(o)[1:3]], 2), collapse = " "),
             n_twice = sum(abs(e) > log(2))) })
## the data and the base run in 2023, region by region: correlation of log y relative to the EU
cor_base_dat <- sapply(models, function(m) cor(log(rel(runs$base[[m]], J)), log(y_rel_dat[, 2])))

sink(file.path(res_dir, "counterfactual.txt"))
cat("Chapter 7: counterfactuals 2000-2023, one fundamental at the EU value, M0, M1, M2, mu = 2\n")
cat("alpha", round(alpha, 3), " beta", round(beta, 3), " delta", round(delta, 4), "\n")
cat("EU values 2000 / 2023 / mean: s", round(c(s_eu[1], s_eu[J], mean(s_eu)), 3),
    "  n", round(c(n_eu[1], n_eu[J], mean(n_eu)), 5), "\n   h", round(c(h_eu[1], h_eu[J], mean(h_eu)), 3),
    "  A", round(c(A_eu[1], A_eu[J], mean(A_eu)), 3), "\n")
cat("Spread across regions, mean over 2000-2023 (sd; A in logs): s", round(sd(rowMeans(sp)), 3),
    " n", round(sd(rowMeans(np)), 5), " log A", round(sd(rowMeans(log(Ap))), 3),
    " h", round(sd(rowMeans(Hp / Ep)), 3), "\n\n")
cat("sd and Moran's I of log y_i; d_sd, d_moran: run minus base, same model and year;\n",
    "var_share: share of the variance of log y of base that the run removes\n")
print(format(tab, digits = 3), row.names = FALSE)
cat("\nCorrelation of the effect in 2023 with the gap of the region from the EU, mean 2000-2023\n")
print(round(cor_gap, 2))
cat("\nM0, 2023: largest losses and gains (log), regions beyond a factor of two\n")
print(do.call(rbind, top), row.names = FALSE)
cat("\nSum of the four effects on sd in 2023 against all four together:\n")
print(round(sapply(models, function(m) c(sum = sum(sapply(c("s", "n", "A", "h"), function(r)
  tab$d_sd[tab$run == r & tab$model == m & tab$year == 2023])),
  all = tab$d_sd[tab$run == "all" & tab$model == m & tab$year == 2023])), 3))
cat("\nBase run against the data in 2023, correlation of log y_i relative to the EU:\n")
print(round(cor_base_dat, 2))
sink()
saveRDS(list(eff = eff, cor_gap = cor_gap, y_rel_dat = y_rel_dat, ids = ids), file.path(res_dir, "effects.rds"))
cat(readLines(file.path(res_dir, "counterfactual.txt")), sep = "\n")
