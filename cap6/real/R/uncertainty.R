###############################################################################
##  uncertainty.R  --  Chapter 6: standard errors of Moran's I, 2000-2040
##
##  Two sources of uncertainty:
##  1. Which regions we have. Block bootstrap of the 234 regions: the regions are
##     grouped in G = 40 blocks of neighbours (k-means on the centroids), B draws of
##     G blocks with replacement, Moran's I on each draw. Blocks keep neighbours
##     together, so the spatial pattern inside a block survives the draw. A region
##     drawn twice gives two copies at the same place: the copies are never
##     neighbours of each other (otherwise Moran's I would be inflated).
##     Neighbours: the five nearest centroids, row-standardised, as in compare.R.
##  2. The forecast after 2023. S scenarios of s_i, n^L_i, log A_i, the share h_i with a
##     degree (H_i = h_i E_i(2023), as in runs.R) and s, n of the
##     EU for 2024-2040: each ARIMA of runs.R is simulated with simulate() of the
##     package forecast, with the residuals of the model as shocks. The shocks of a
##     scenario are the residuals of the same years for all series and regions
##     (years drawn with replacement from 2002-2023), so the regions move together as
##     in the data. Each scenario is run with M0, M1, M2 and both cases.
##  Combined: scenario b is paired with block draw b, so after 2023 the spread holds
##  both sources; up to 2023 the scenarios are equal and only the regions vary.
##  The ARIMA orders stay those chosen on the data (no new auto.arima per scenario).
##
##  Usage: Rscript uncertainty.R [B] [S]   (default B = 1000, S = 500)
##  Reads results/inputs.rds, runs_<case>.rds (central runs) and the data.
##  Also the standard errors of Moran's I of the fundamentals (Table tab:cl-data-moran,
##  means over 2000-2023 as in data.R), with the same block draws.
##  Writes results/uncertainty.rds, uncertainty.txt and uncertainty.csv (the figure of
##  the tests is drawn by tests_figure.R). Draws and scenarios are cached in results/unc_cache/
##  (one file each); delete the folder to run them again.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
data_dir <- file.path(here, "..", "data"); res_dir <- file.path(here, "..", "results")
fig_dir <- file.path(here, "..", "figures")
source(file.path(here, "grid.R"))
source(file.path(here, "model_distance.R"))
suppressMessages({library(parallel); library(forecast); library(sf)})

args <- commandArgs(TRUE)
B <- if (length(args) >= 1) as.integer(args[1]) else 1000     # block draws
S <- if (length(args) >= 2) as.integer(args[2]) else 500      # forecast scenarios
G <- 40                                                       # blocks
cache <- file.path(res_dir, "unc_cache"); dir.create(cache, showWarnings = FALSE)
cores <- max(1, detectCores() - 1)

## ---- inputs, as in runs.R ------------------------------------------------------------
inp <- readRDS(file.path(res_dir, "inputs.rds"))
reg <- readRDS(file.path(data_dir, "regions.rds"))
panel <- readRDS(file.path(data_dir, "panel.rds"))
D <- readRDS(file.path(data_dir, "D.rds"))$D
ids <- inp$ids; N <- length(ids)
alpha <- inp$alpha; beta <- inp$beta; gamma <- 1 - alpha - beta; delta <- inp$delta
K0 <- inp$K0; L0 <- inp$L0; H0 <- inp$H0; A0 <- inp$A0
years <- 2000:2023; T_end <- 40; J <- length(years); h <- T_end - J + 1   # 17 years, 2024-2040
Hp_data <- inp$Hp[, 1:J]; hp <- inp$hp; E23 <- inp$E23; Ap_data <- inp$Ap[, 1:J]
sp <- inp$cases$n_i.s_i$s[, 1:J]; np <- inp$cases$n_i.s_i$n[, 1:J]
s_eu_y <- inp$cases$common$s[1, 1:J]; n_eu_y <- inp$cases$common$n[1, 1:J]
lgt <- function(p) log(p / (1 - p)); ilgt <- function(x) 1 / (1 + exp(-x))

## ---- Moran's I with copies ------------------------------------------------------------
xy <- st_coordinates(reg$cent); Dc <- as.matrix(dist(xy))
W_of <- function(idx) {                                      # five nearest, copies excluded
  m <- length(idx); d <- Dc[idx, idx]; d[outer(idx, idx, "==")] <- Inf
  nb <- t(apply(d, 1, function(r) order(r)[1:5]))
  W <- matrix(0, m, m); W[cbind(rep(1:m, each = 5), as.vector(t(nb)))] <- 1 / 5; W
}
moran_cols <- function(W, V) {                               # Moran's I of the log of each column
  Z <- sweep(log(V), 2, colMeans(log(V))); colSums(Z * (W %*% Z)) / colSums(Z^2)
}
W_all <- W_of(1:N)

## the values: data of 2000-2023 and runs, one column per (variable, year)
yr <- function(y, v) { p <- panel[panel$YEAR == y, ]; p[[v]][match(ids, p$NUTSCODE)] }
vars <- c("L", "K", "y")
dat <- do.call(cbind, lapply(vars, function(v) sapply(years, function(y)
  if (v == "y") yr(y, "Y") / yr(y, "E") else yr(y, v))))
run_vals <- function(x) cbind(x$piL, x$piK, x$y)              # 3 x 41 columns
cases <- c("common", "n_i.s_i"); models <- c("M0", "M1", "M2")
central <- lapply(setNames(cases, cases), function(cs) readRDS(file.path(res_dir, paste0("runs_", cs, ".rds"))))
Vc <- do.call(cbind, lapply(cases, function(cs) do.call(cbind, lapply(models, function(m) run_vals(central[[cs]][[m]])))))
dims <- list(2000:2040, vars, models, cases)
I_dat <- matrix(moran_cols(W_all, dat), J, 3, dimnames = list(years, vars))
I_cen <- array(moran_cols(W_all, Vc), c(T_end + 1, 3, 3, 2), dimnames = dims)
## check: same Moran's I as compare.R on all 234 regions
cmp <- read.csv(file.path(res_dir, "compare.csv"))
stopifnot(max(abs(I_cen["2040", "L", , "common"] - cmp$moranL[cmp$case == "common"])) < 1e-10,
          max(abs(I_cen["2040", "K", , "n_i.s_i"] - cmp$moranK[cmp$case == "n_i.s_i"])) < 1e-10)

## ---- blocks and draws ---------------------------------------------------------------
set.seed(2026)
km <- kmeans(xy, centers = G, nstart = 50, iter.max = 100)
blocks <- split(seq_len(N), km$cluster)
draws <- lapply(seq_len(max(B, S)), function(b) unlist(blocks[sample(G, G, replace = TRUE)], use.names = FALSE))
yrs_draw <- matrix(sample(3:J, S * h, replace = TRUE), S, h)  # residual years 2002-2023

## ---- part 1: block bootstrap of the data and of the central runs ------------------------
f1 <- file.path(cache, paste0("boot_", B, ".rds"))
if (!file.exists(f1)) {
  bt <- mclapply(seq_len(B), function(b) { idx <- draws[[b]]; W <- W_of(idx)
    list(dat = moran_cols(W, dat[idx, ]), run = moran_cols(W, Vc[idx, ])) }, mc.cores = cores)
  saveRDS(bt, f1)
}
bt <- readRDS(f1)
boot_dat <- array(t(sapply(bt, `[[`, "dat")), c(B, J, 3), dimnames = list(NULL, years, vars))
boot_run <- array(t(sapply(bt, `[[`, "run")), c(B, T_end + 1, 3, 3, 2), dimnames = c(list(NULL), dims))

## ---- the fundamentals of Table tab:cl-data-moran: means over 2000-2023, as in data.R ----
## log A, s, n, log K, log L; Moran's I of the values themselves (no log taken here)
moran_lev <- function(W, V) { Z <- sweep(V, 2, colMeans(V)); colSums(Z * (W %*% Z)) / colSums(Z^2) }
fund <- cbind(A = rowMeans(log(Ap_data)), s = rowMeans(sp), n = rowMeans(np),
              K = rowMeans(log(sapply(years, yr, v = "K"))), L = rowMeans(log(sapply(years, yr, v = "L"))))
I_fund <- moran_lev(W_all, fund)
boot_fund <- t(sapply(seq_len(B), function(b) { idx <- draws[[b]]; moran_lev(W_of(idx), fund[idx, ]) }))
se_fund <- apply(boot_fund, 2, sd)

## ---- part 2: forecast scenarios -------------------------------------------------------
fit <- function(v) auto.arima(ts(v, start = years[1]))
mods <- list(s = lapply(1:N, function(i) fit(lgt(sp[i, ]))), n = lapply(1:N, function(i) fit(np[i, ])),
             A = lapply(1:N, function(i) fit(log(Ap_data[i, ]))), h = lapply(1:N, function(i) fit(lgt(hp[i, ]))),
             s_eu = fit(lgt(s_eu_y)), n_eu = fit(n_eu_y))
## the central forecast of these models is the one of runs.R
stopifnot(max(abs(exp(sapply(mods$A, function(m) forecast(m, h = h)$mean)) - t(inp$Ap[, J + 1:h]))) < 1e-8,
          max(abs(ilgt(sapply(mods$h, function(m) forecast(m, h = h)$mean)) * rep(E23, each = h) - t(inp$Hp[, J + 1:h]))) < 1e-8)
sim1 <- function(m, yrs) as.numeric(stats::simulate(m,   # model_distance.R has its own simulate()
   nsim = h, future = TRUE, innov = residuals(m)[yrs]))
scenario <- function(b) {
  f <- file.path(cache, sprintf("scen_%04d.rds", b)); if (file.exists(f)) return(readRDS(f))
  yrs <- yrs_draw[b, ]
  fs <- ilgt(t(sapply(mods$s, sim1, yrs))); fn <- t(sapply(mods$n, sim1, yrs)); fA <- t(sapply(mods$A, sim1, yrs))
  cs_in <- list(common  = list(s = matrix(c(s_eu_y, ilgt(sim1(mods$s_eu, yrs))), N, J + h, byrow = TRUE),
                               n = matrix(c(n_eu_y, sim1(mods$n_eu, yrs)), N, J + h, byrow = TRUE)),
                n_i.s_i = list(s = cbind(sp, fs), n = cbind(np, fn)))
  Ap <- cbind(Ap_data, exp(fA)); Hp <- cbind(Hp_data, ilgt(t(sapply(mods$h, sim1, yrs))) * E23)
  V <- do.call(cbind, lapply(cases, function(cs) do.call(cbind, lapply(models, function(m)
    run_vals(run_T(T_end, m, mu = 2, s = cs_in[[cs]]$s, n = cs_in[[cs]]$n, gA = 0, Ap = Ap, Hp = Hp))))))
  idx <- draws[[b]]
  out <- list(full = moran_cols(W_all, V), comb = moran_cols(W_of(idx), V[idx, ]),
              range_s = range(fs[, h]), range_A = range(fA[, h]))
  saveRDS(out, f); out
}
t0 <- Sys.time()
sc <- mclapply(seq_len(S), scenario, mc.cores = cores, mc.preschedule = FALSE)
stopifnot(all(sapply(sc, is.list)))
cat("scenarios done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
sc_full <- array(t(sapply(sc, `[[`, "full")), c(S, T_end + 1, 3, 3, 2), dimnames = c(list(NULL), dims))
sc_comb <- array(t(sapply(sc, `[[`, "comb")), c(S, T_end + 1, 3, 3, 2), dimnames = c(list(NULL), dims))

## ---- standard errors -----------------------------------------------------------------
## total: block bootstrap up to 2023 (the scenarios are equal there), paired scenarios
## and block draws after 2023; forecast only: the scenarios on all 234 regions
after <- as.character(2024:2040)
se_tot <- apply(boot_run, 2:5, sd); se_tot[after, , , ] <- apply(sc_comb, 2:5, sd)[after, , , ]
se_fc <- apply(sc_full, 2:5, sd)
q_tot <- apply(boot_run, 2:5, quantile, c(0.025, 0.975))
q_tot[, after, , , ] <- apply(sc_comb, 2:5, quantile, c(0.025, 0.975))[, after, , , ]
se_dat <- apply(boot_dat, 2:3, sd); q_dat <- apply(boot_dat, 2:3, quantile, c(0.025, 0.975))

tab <- do.call(rbind, lapply(cases, function(cs) do.call(rbind, lapply(models, function(m)
  do.call(rbind, lapply(vars, function(v) data.frame(case = cs, model = m, var = v, year = 2000:2040,
    I = I_cen[, v, m, cs], se = se_tot[, v, m, cs], se_forecast = se_fc[, v, m, cs],
    lo_normal = I_cen[, v, m, cs] - 1.96 * se_tot[, v, m, cs], hi_normal = I_cen[, v, m, cs] + 1.96 * se_tot[, v, m, cs],
    lo_pct = q_tot[1, , v, m, cs], hi_pct = q_tot[2, , v, m, cs], row.names = NULL)))))))
tab_dat <- do.call(rbind, lapply(vars, function(v) data.frame(case = "data", model = "data", var = v, year = years,
  I = I_dat[, v], se = se_dat[, v], se_forecast = 0, lo_normal = I_dat[, v] - 1.96 * se_dat[, v],
  hi_normal = I_dat[, v] + 1.96 * se_dat[, v], lo_pct = q_dat[1, , v], hi_pct = q_dat[2, , v], row.names = NULL)))
tab <- rbind(tab_dat, tab)
write.csv(tab, file.path(res_dir, "uncertainty.csv"), row.names = FALSE)

## M1 and M2 against M0 in 2040, same draws: difference and its standard error
diff_se <- do.call(rbind, lapply(cases, function(cs) do.call(rbind, lapply(vars, function(v)
  do.call(rbind, lapply(c("M1", "M2"), function(m) {
    d <- sc_comb[, "2040", v, m, cs] - sc_comb[, "2040", v, "M0", cs]
    data.frame(case = cs, var = v, model = m, diff = I_cen["2040", v, m, cs] - I_cen["2040", v, "M0", cs], se = sd(d))
  }))))))
## change 2000-2040 of the same model, same draws: change and its standard error
chg_se <- do.call(rbind, lapply(cases, function(cs) do.call(rbind, lapply(vars, function(v)
  do.call(rbind, lapply(models, function(m) {
    d <- sc_comb[, "2040", v, m, cs] - sc_comb[, "2000", v, m, cs]
    data.frame(case = cs, var = v, model = m, change = I_cen["2040", v, m, cs] - I_cen["2000", v, m, cs], se = sd(d))
  }))))))
saveRDS(list(blocks = blocks, B = B, S = S, G = G, I_fund = I_fund, se_fund = se_fund, I_dat = I_dat, I_cen = I_cen, boot_dat = boot_dat,
             boot_run = boot_run, sc_full = sc_full, sc_comb = sc_comb, tab = tab, diff_se = diff_se,
             chg_se = chg_se, ranges = t(sapply(sc, function(x) c(x$range_s, x$range_A)))),
        file.path(res_dir, "uncertainty.rds"))

sink(file.path(res_dir, "uncertainty.txt"))
cat("Standard errors of Moran's I. Block bootstrap: G =", G, "blocks of", paste(range(lengths(blocks)), collapse = "-"),
    "regions, B =", B, "draws. Forecast: S =", S, "scenarios, paired with the first S draws after 2023.\n\n")
cat("Fundamentals, means over 2000-2023 (Table tab:cl-data-moran): Moran's I and standard error\n")
print(round(rbind(I = I_fund, se = se_fund), 3)); cat("\n")
sel <- tab[tab$year %in% c(2000, 2023, 2040), ]
sel[, -(1:4)] <- round(sel[, -(1:4)], 3)
print(sel[order(match(sel$case, c("data", cases)), sel$var, sel$model, sel$year), ], row.names = FALSE)
cat("\nM1 and M2 minus M0 in 2040 (same draws): difference and standard error\n")
print(transform(diff_se, diff = round(diff, 3), se = round(se, 3)), row.names = FALSE)
cat("\nChange 2000-2040 of the same model (same draws): change and standard error\n")
print(transform(chg_se, change = round(change, 3), se = round(se, 3)), row.names = FALSE)
cat("\nNormality: largest gap between the normal and the percentile 95% bounds, all runs, variables and years\n")
r <- tab$case != "data"
print(round(c(lo = max(abs(tab$lo_normal[r] - tab$lo_pct[r])), hi = max(abs(tab$hi_normal[r] - tab$hi_pct[r])),
              median_se = median(tab$se[r])), 3))
cat("Shapiro-Wilk p-values, Moran's I in 2040 over the paired draws:\n")
print(round(sapply(cases, function(cs) sapply(vars, function(v) sapply(models, function(m)
  shapiro.test(sc_comb[, "2040", v, m, cs])$p.value))), 3))
cat("\nForecast scenarios, range over scenarios of the extremes in 2040: s_i min, s_i max, log A_i min, log A_i max\n")
print(round(apply(t(sapply(sc, function(x) c(x$range_s, x$range_A))), 2, quantile, c(0.025, 0.5, 0.975)), 3))
sink()
cat(readLines(file.path(res_dir, "uncertainty.txt")), sep = "\n")


