###############################################################################
##  compare.R  --  Chapter 6, from 2000: the runs on the regions of the EU,
##                 in 2023 and in 2040
##
##  Runs nothing. Reads the runs of runs.R, all at mu_L = mu_K = 2, from 2000 (t = 0)
##  to 2040 (t = 40). For each case and model, in 2040:
##    moranK, moranL, moranY: Moran's I of the logs of the capital shares, of the
##      labour shares and of output per head y_i = Y_i/(L_i + H_i), five nearest
##      centroids, as in Section 6.1;
##    gapK, gapL, gapY: largest distance of the capital shares, of the labour shares and
##      of output per head from M0, in logs (gapK23, gapL23, gapY23: in 2023);
##    level: H/L^eff over H/L;
##    lossL_pc, lossK_pc: labour and capital lost on the way in the last year, per cent.
##  The check at t = 23, 2023, against the data (y_i in the data: Y_i over employment):
##    moranK23, moranL23, moranY23: Moran's I in 2023;
##    r2K, r2L, r2Y: share of the change 2000-2023 of the data explained by the run,
##      1 - sum (data - run)^2 / sum data^2, changes in logs of the capital shares,
##      the labour shares and y_i relative to the EU. "No change" keeps 2000: R2 = 0;
##    corK, corL, corY: correlation of the two changes;
##    totK, totL, totY: growth 2000-2023 of the EU totals, run minus data, in logs.
##  Benchmark for output per head: A_i, H_i of 2023 and K_i, L_i of 2000, R2 and correlation.
##  Flows of labour in M2 and the correlation of log e_i with log psi_i in M2, in 2040,
##  distances in km.
##  Writes results/compare.csv and compare.txt.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
data_dir <- file.path(here, "..", "data"); res_dir <- file.path(here, "..", "results")
source(file.path(here, "grid.R"))
source(file.path(here, "model_distance.R"))
suppressMessages({library(spdep); library(sf); library(SpatialPack)})

inp <- readRDS(file.path(res_dir, "inputs.rds"))
reg <- readRDS(file.path(data_dir, "regions.rds"))
panel <- readRDS(file.path(data_dir, "panel.rds"))
Dl <- readRDS(file.path(data_dir, "D.rds")); D <- Dl$D; km <- Dl$km
ids <- inp$ids; N <- length(ids); gamma <- 1 - inp$alpha - inp$beta
phiK <- 0.02; phiL <- 0.2                                       # as in model_distance.R

## Moran's I of log v, five nearest centroids, row-standardised (Section 6.1)
Wm <- listw2mat(nb2listw(knn2nb(knearneigh(reg$cent, k = 5)), style = "W"))
moran <- function(v) { z <- log(v) - mean(log(v)); sum(Wm * outer(z, z)) / sum(z^2) }

## the data, regions in the order of ids
yr <- function(y, v) { p <- panel[panel$YEAR == y, ]; p[[v]][match(ids, p$NUTSCODE)] }
dat <- list(K = cbind(yr(2000, "K"), yr(2023, "K")), L = cbind(yr(2000, "L"), yr(2023, "L")),
            Y = cbind(yr(2000, "Y"), yr(2023, "Y")), E = cbind(yr(2000, "E"), yr(2023, "E")))
sh <- function(M) sweep(M, 2, colSums(M), "/")
dK <- sh(dat$K); dL <- sh(dat$L)
dY <- sweep(dat$Y / dat$E, 2, colSums(dat$Y) / colSums(dat$E), "/")
chg <- function(M) log(M[, 2] / M[, 1])
r2 <- function(d, s) 1 - sum((d - s)^2) / sum(d^2)
tot_data <- sapply(dat, function(M) log(sum(M[, 2]) / sum(M[, 1])))
## benchmark for output per head: A_i and H_i of 2023 from the data, K_i and L_i kept at
## 2000 (nothing moves). A_i is the residual of the output of the data, so it already holds
## most of the change of output per head
bench_y <- local({ a <- inp$alpha; b <- inp$beta; g <- 1 - a - b
  Y0 <- inp$Ap[, 1] * inp$K0^a * inp$L0^b * inp$Hp[, 1]^g
  Y1 <- inp$Ap[, 24] * inp$K0^a * inp$L0^b * inp$Hp[, 24]^g
  s <- chg(sweep(cbind(Y0 / (inp$L0 + inp$Hp[, 1]), Y1 / (inp$L0 + inp$Hp[, 24])), 2,
                 c(sum(Y0) / sum(inp$L0 + inp$Hp[, 1]), sum(Y1) / sum(inp$L0 + inp$Hp[, 24])), "/"))
  c(r2Y = r2(chg(dY), s), corY = cor(chg(dY), s)) })

cases <- c("common", "n_i.s_i")
runs_of <- function(cs, g = 0) readRDS(file.path(res_dir, paste0("runs_", cs, ".rds")))

k23 <- 24                                                       # column of t = 23, 2023
check <- function(x) {
  k <- k23; E <- x$L + x$H
  sK <- x$piK[, c(1, k)]; sL <- x$L[, c(1, k)] / rep(colSums(x$L[, c(1, k)]), each = N)
  sY <- sweep(x$Y[, c(1, k)] / E[, c(1, k)], 2, colSums(x$Y[, c(1, k)]) / colSums(E[, c(1, k)]), "/")
  c(moranK23 = moran(x$piK[, k]), moranL23 = moran(x$piL[, k]), moranY23 = moran(x$y[, k]),
    gapL23 = NA, r2K = r2(chg(dK), chg(sK)), r2L = r2(chg(dL), chg(sL)), r2Y = r2(chg(dY), chg(sY)),
    corK = cor(chg(dK), chg(sK)), corL = cor(chg(dL), chg(sL)), corY = cor(chg(dY), chg(sY)),
    totK = log(x$Kt[k] / x$Kt[1]) - tot_data[["K"]], totL = log(x$Lt[k] / x$Lt[1]) - tot_data[["L"]],
    totY = log(x$Yt[k] / x$Yt[1]) - tot_data[["Y"]])
}
measures <- function(runs, cs) {
  k0 <- ncol(runs$M0$piK)
  t(sapply(names(runs), function(m) { x <- runs[[m]]; k <- ncol(x$piK)
    yT <- x$Y[, k] / (x$L[, k] + x$H[, k])
    out <- c(moranK = moran(x$piK[, k]), moranL = moran(x$piL[, k]), moranY = moran(yT),
      gapK = max(abs(log(x$piK[, k] / runs$M0$piK[, k0]))),
      gapL = max(abs(log(x$piL[, k] / runs$M0$piL[, k0]))),
      level = x$HLe[k] / x$HL[k],
      lossL_pc = 100 * (x$lossL[k] - x$lossL[k - 1]) / x$Let[k],
      lossK_pc = 100 * (x$lossK[k] - x$lossK[k - 1]) / x$Kt[k], check(x))
    out["gapL23"] <- max(abs(log(x$piL[, k23] / runs$M0$piL[, k23])))
    out["gapK23"] <- max(abs(log(x$piK[, k23] / runs$M0$piK[, k23])))
    out["gapY23"] <- max(abs(log(x$y[, k23] / runs$M0$y[, k23])))
    out["gapY"] <- max(abs(log(x$y[, k] / runs$M0$y[, k0])))
    out
  }))
}

tab <- NULL
for (cs in cases)
  tab <- rbind(tab, data.frame(case = cs, model = c("M0", "M1", "M2"), measures(runs_of(cs), cs), row.names = NULL))
tab <- tab[order(match(tab$case, cases), tab$model), ]
write.csv(tab, file.path(res_dir, "compare.csv"), row.names = FALSE)

## the data and the inputs
data_moran <- rbind(`2000` = c(K = moran(dK[, 1]), L = moran(dL[, 1]), Y = moran(dY[, 1])),
                    `2023` = c(K = moran(dK[, 2]), L = moran(dL[, 2]), Y = moran(dY[, 2])))
data_change <- c(sd_K = sd(chg(dK)), sd_L = sd(chg(dL)), sd_Y = sd(chg(dY)),
                 mae_K = mean(abs(chg(dK))), mae_L = mean(abs(chg(dL))), mae_Y = mean(abs(chg(dY))))
s_bar <- rowMeans(inp$cases$n_i.s_i$s[, 1:24]); n_bar <- rowMeans(inp$cases$n_i.s_i$n[, 1:24])   # means 2000-2023
psi0 <- inp$A0 * inp$H0^gamma; psi23 <- inp$Ap[, 24] * inp$Hp[, 24]^gamma
z <- n_bar - mean(n_bar)                                        # n can be negative: Moran's I in levels
inputs_moran <- c(psi2000 = moran(psi0), psi2023 = moran(psi23), s = moran(s_bar),
                  n = sum(Wm * outer(z, z)) / sum(z^2), K0 = moran(inp$K0), L0 = moran(inp$L0))
## how much the fundamentals moved in the data, 2000-2023: change of the shares of psi, in logs
psi_change <- c(sd = sd(log((psi23 / sum(psi23)) / (psi0 / sum(psi0)))),
                cor_A = cor(log(inp$Ap[, 24] / inp$Ap[, 1]), log(inp$Hp[, 24] / inp$Hp[, 1])))

## Flows of labour in M2, in 2040: sent_pc per cent of effective labour per year, share lost,
## mean km of a move
flows_L <- function(x) { k <- ncol(x$Le); Le <- x$Le[, k]; w <- x$w[, k]
  sent <- phiL * pmax(outer(w, w, "-"), 0) * outer(Le, Le) / sum(Le)
  c(sent_pc = 100 * sum(sent) / sum(Le), lost_share = 1 - sum(fac(2) * sent) / sum(sent),
    km_move = sum(km * sent) / sum(sent))
}
M2_of <- lapply(setNames(cases, cases), function(cs) runs_of(cs, 0)$M2)
tab_flows_L <- t(sapply(cases, function(cs) flows_L(M2_of[[cs]])))
## the same correlation with the modified t-test of Clifford, Richardson and Hemon (1989),
## SpatialPack::modified.ttest: neighbouring regions are alike, so the test uses an effective
## sample size instead of N. Coordinates of the centroids in km.
mt_e_psi <- t(sapply(cases, function(cs) { x <- M2_of[[cs]]; k <- ncol(x$e)
  m <- modified.ttest(log(x$e[, k]), log(x$psi[, k]), st_coordinates(reg$cent) / 1000)
  c(r = m$corr, ESS = m$ESS, p = m$p.value) }))
cor_e_psi <- sapply(cases, function(cs) { x <- M2_of[[cs]]; k <- ncol(x$e)
  cor(log(x$e[, k]), log(x$psi[, k])) })
## level of M2 on the way: (H/L^eff)/(H/L) in 2023 and 2040
level_path <- t(sapply(cases, function(cs) { x <- M2_of[[cs]]
  c(t23 = x$HLe[24] / x$HL[24], t40 = x$HLe[41] / x$HL[41]) }))

## how many regions differ from M0 by more than a factor of two, labour shares in 2040
far_M0 <- t(sapply(cases, function(cs) { r <- runs_of(cs, 0)
  sapply(c("M1", "M2"), function(m) { d <- abs(log(r[[m]]$piL[, 41] / r$M0$piL[, 41]))
    c(n_twice = sum(d > log(2)), median = median(d)) }) }))
colnames(far_M0) <- c("M1_n_twice", "M1_median", "M2_n_twice", "M2_median")
dublin <- sapply(c("M0", "M1", "M2"), function(m) N * runs_of("common", 0)[[m]]$piL[match("IE06", ids), c(1, 41)])
rownames(dublin) <- c("2000", "2040")

sink(file.path(res_dir, "compare.txt"))
cat("Chapter 6: the three models on the", N, "regions from 2000 to 2040, mu_L = mu_K = 2\n")
cat("alpha", round(inp$alpha, 3), " beta", round(inp$beta, 3), " delta", round(inp$delta, 4),
    " s (EU, 2000-2023)", round(inp$s_eu, 3), " n (EU, 2000-2023)", round(inp$n_eu, 5), "\n\n")
cat("Moran's I of the inputs (logs; n in levels; s, n means 2000-2023):\n"); print(round(inputs_moran, 3))
cat("\nData, change 2000-2023 of the shares of psi (sd of the log change) and correlation of the\n",
    "changes of log A and log H:\n"); print(round(psi_change, 3))
cat("\nData, Moran's I of the shares and of y relative to the EU:\n"); print(round(data_moran, 3))
cat("\nData, change 2000-2023 (logs): sd and mean absolute change (= MAE of no change)\n")
print(round(data_change, 3))
cat("Data, growth of the EU totals 2000-2023 (logs):\n"); print(round(tot_data, 3))
cat("Benchmark for output per head, A and H of 2023, K and L of 2000:\n"); print(round(bench_y, 3))
cat("\nRuns: in 2040 (t = 40) and the check in 2023 (t = 23)\n")
print(format(tab, digits = 3), row.names = FALSE)
cat("\nLabour shares in 2040: regions with more than twice or less than half of M0, median |log| gap\n"); print(round(far_M0, 2))
cat("Dublin (IE06), labour share over the mean, common rates:\n"); print(round(dublin, 1))
cat("\nFlows of labour in M2, 2040\n"); print(round(tab_flows_L, 3))
cat("\nM2, 2040: correlation of log e_i with log psi_i\n"); print(round(cor_e_psi, 2))
cat("Modified t-test (Clifford et al. 1989): correlation, effective sample size, p-value\n"); print(signif(mt_e_psi, 3))
cat("\nLevel of M2: (H/L^eff)/(H/L) in 2023 and 2040\n"); print(round(level_path, 3))
sink()
cat(readLines(file.path(res_dir, "compare.txt")), sep = "\n")
