###############################################################################
##  runs.R  --  Chapter 6: the three models of Chapter 5 on the regions of the EU, from 2000
##
##  Same models and solver as Chapter 5 (model_distance.R, the copy in this folder,
##  which also takes rates and levels by year), mu_L = mu_K = 2, phi_K = 0.02 and
##  phi_L = 0.2 of Table tab:param. Only the inputs change, and they come from the data
##  (data.R, distance.R):
##    N = 234 NUTS 2 regions, D = distance between centroids, units of 100 km;
##    alpha, beta estimated on 2000-2023, delta = EU mean of consumption of fixed capital
##      over capital, 2000-2023, one value for all regions;
##    K_i(0), L_i(0), H_i(0), Y_i(0) of 2000 in units close to one: Y and K over the mean
##      of Y of 2000, L and H over the mean of employment of 2000.
##  t = 0 is 2000, one period is one year: t = 23 is 2023, the check against the data,
##  and the runs stop at t = 40, 2040.
##  2000-2023, the data year by year (the value of year 2000 + j holds during [j, j + 1)):
##    A_i = Y_i / (K_i^alpha L_i^beta H_i^gamma) and H_i of each year;
##    s_i, n^L_i of each year; common rates: the EU values of each year, sum of
##      investment / sum of value added and sum of natural change / sum of population.
##  From 2024 (no data), 2024-2040:
##    s_i, n^L_i, log A_i: univariate forecast of the series 2000-2023 of each region,
##      auto.arima() of the package forecast (Hyndman); common rates: forecast of the
##      EU series. The forecast of year y holds during [y - 2000, y - 1999), as the data.
##      s is a share between 0 and 1: its forecast is made on logit s = log(s/(1 - s)) and
##      brought back with s = 1/(1 + e^-x), so it stays between 0 and 1.
##    H_i: the share of employment with a degree, h_i = H_i/(L_i + H_i), is forecast in
##      the same way, on logit h, and H_i(t) = h_i(t) E_i(2023), with E_i(2023) the
##      employment of region i in 2023. Forecasting H_i alone would count twice the
##      workers who get a degree, since in the model they do not leave L_i.
##  The two cases of Chapter 5:
##    common   A_i, H_i, K_i(0), L_i(0) of the data, s and n of the EU
##    n_i.s_i  and s_i and n^L_i of the data
##  Models M0, M1, M2. No g_A: A_i comes from the forecast.
##  Saves results/runs_<case>.rds, inputs.rds and forecast.txt (delete the runs to run again).
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
data_dir <- file.path(here, "..", "data"); res_dir <- file.path(here, "..", "results")
source(file.path(here, "grid.R"))
source(file.path(here, "model_distance.R"))
suppressMessages({library(parallel); library(forecast)})

## ---- inputs from the data (simulate() of model_distance.R reads them as globals) ----
reg <- readRDS(file.path(data_dir, "regions.rds"))
panel <- readRDS(file.path(data_dir, "panel.rds"))
D <- readRDS(file.path(data_dir, "D.rds"))$D
ids <- reg$ids; N <- length(ids)
alpha <- reg$alpha; beta <- reg$beta; gamma <- 1 - alpha - beta; delta <- reg$delta
years <- 2000:2023; T_end <- 40                          # t = 23 is 2023, t = 40 is 2040
mat <- function(v) sapply(years, function(y) { p <- panel[panel$YEAR == y, ]; unname(p[[v]][match(ids, p$NUTSCODE)]) })
uY <- mean(mat("Y")[, 1]); uE <- mean(mat("E")[, 1])    # units: mean output, mean employment of 2000
Kp <- mat("K") / uY; Lp <- mat("L") / uE; Hp <- mat("H") / uE
Ap <- (mat("Y") / uY) / (Kp^alpha * Lp^beta * Hp^gamma)
K0 <- Kp[, 1]; L0 <- Lp[, 1]; H0 <- Hp[, 1]; A0 <- Ap[, 1]
sp <- mat("s"); np <- mat("n")
eu <- function(a, b) sapply(years, function(y) { p <- panel[panel$YEAR == y, ]; sum(p[[a]]) / sum(p[[b]]) })
s_eu <- with(panel, sum(I) / sum(Ynom)); n_eu <- with(panel, sum(N) / sum(P))
## forecast 2024-2040 of one series 2000-2023, auto.arima(); returns the h values and the model
h <- T_end - length(years) + 1                          # 17 years, 2024-2040
fc <- function(v) { m <- auto.arima(ts(v, start = years[1]))
  list(f = as.numeric(forecast(m, h = h)$mean), m = as.character(m)) }
fc_rows <- function(M) { r <- lapply(seq_len(nrow(M)), function(i) fc(M[i, ]))
  list(f = t(sapply(r, `[[`, "f")), m = sapply(r, `[[`, "m")) }
lgt <- function(p) log(p / (1 - p)); ilgt <- function(x) 1 / (1 + exp(-x))   # logit and back
f_s <- fc_rows(lgt(sp)); f_s$f <- ilgt(f_s$f); f_n <- fc_rows(np); f_A <- fc_rows(log(Ap))
s_eu_y <- eu("I", "Ynom"); n_eu_y <- eu("N", "P")
f_seu <- fc(lgt(s_eu_y)); f_seu$f <- ilgt(f_seu$f); f_neu <- fc(n_eu_y)
hp <- Hp / (Hp + Lp); E23 <- Hp[, length(years)] + Lp[, length(years)]   # share with a degree, employment 2023
f_h <- fc_rows(lgt(hp)); f_h$f <- ilgt(f_h$f)
Hp_data <- Hp
Ap <- cbind(Ap, exp(f_A$f))                             # 2000-2040
Hp <- cbind(Hp, f_h$f * E23)                            # 2000-2040: share forecast times employment of 2023
## one column per year 2000-2040: the data up to 2023, the forecast from 2024
cases <- list(common  = list(s = matrix(c(s_eu_y, f_seu$f), N, length(years) + h, byrow = TRUE),
                             n = matrix(c(n_eu_y, f_neu$f), N, length(years) + h, byrow = TRUE)),
              n_i.s_i = list(s = cbind(sp, f_s$f), n = cbind(np, f_n$f)))
sink(file.path(res_dir, "forecast.txt"))
cat("Forecast 2024-2040, auto.arima() of the package forecast, series 2000-2023\n\n")
for (v in list(list("s_i (models on logit s)", f_s, sp), list("n_i", f_n, np), list("log A_i", f_A, log(Ap[, 1:24])),
                list("h_i, share with a degree (models on logit h)", f_h, hp))) {
  cat(v[[1]], "- models chosen (number of regions):\n")
  print(sort(table(sub(" *$", "", v[[2]]$m)), decreasing = TRUE))
  cat("range 2023 (data):", round(range(v[[3]][, 24]), 4), " range 2040 (forecast):", round(range(v[[2]]$f[, h]), 4), "\n")
  cat("mean 2000-2023:", round(mean(v[[3]]), 4), " mean 2024-2040:", round(mean(v[[2]]$f), 4), "\n\n")
}
cat("EU s (logit):", f_seu$m, " 2023:", round(s_eu_y[24], 4), " 2040:", round(f_seu$f[h], 4), "\n")
cat("EU share with a degree: 2000", round(sum(Hp_data[, 1]) / sum(Hp_data[, 1] + Lp[, 1]), 3), " 2023",
    round(sum(Hp_data[, 24]) / sum(E23), 3), " 2040", round(sum(Hp[, 41]) / sum(E23), 3), "\n")
cat("EU H, log change 2000-2023:", round(log(sum(Hp_data[, 24]) / sum(Hp_data[, 1])), 3), " 2023-2040:",
    round(log(sum(Hp[, 41]) / sum(Hp_data[, 24])), 3), "\n")
cat("EU n:", f_neu$m, " 2023:", round(n_eu_y[24], 5), " 2040:", round(f_neu$f[h], 5), "\n")
sink()
cat(readLines(file.path(res_dir, "forecast.txt")), sep = "\n")
stopifnot(!anyNA(Ap), !anyNA(Hp), !anyNA(sp), !anyNA(np), length(A0) == N, nrow(D) == N)
saveRDS(list(ids = ids, years = years, A0 = A0, H0 = H0, K0 = K0, L0 = L0, Ap = Ap, Hp = Hp, hp = hp, E23 = E23,
             cases = cases, alpha = alpha, beta = beta, delta = delta, s_eu = s_eu, n_eu = n_eu),
        file.path(res_dir, "inputs.rds"))

run_models <- c("M0", "M1", "M2")
for (cs in names(cases)) { g <- 0                       # g_A is not used: Ap covers 2000-2040
  f <- file.path(res_dir, paste0("runs_", cs, ".rds"))
  if (file.exists(f)) next
  t0 <- Sys.time()
  one <- function(m) run_T(T_end, m, mu = 2, s = cases[[cs]]$s, n = cases[[cs]]$n, gA = g, Ap = Ap, Hp = Hp)
  runs <- setNames(mclapply(run_models, one, mc.cores = 3), run_models)
  stopifnot(all(sapply(runs, is.list)))                   # a failed run returns an error
  saveRDS(runs, f)
  cat(cs, "done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
}
