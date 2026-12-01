###############################################################################
##  data.R  --  Chapter 6, Section 6.1: the fundamentals in the data, 2000-2023
##
##  Reads the ARDECO series saved by download.R (run it first) and builds, for
##  the NUTS 2 regions of the EU27 (NUTS 2024, without the 8 outermost regions and
##  without Ceuta and Melilla, the two Spanish cities in North Africa),
##  a panel 2000-2023 with these measures:
##    Y_i  gross value added, constant 2020 prices, over the national price level
##         of 2020 (EU27 = 100); K_i capital stock, the same units
##    H_i  employment times the share of the population aged 25-64 with tertiary
##         education (ISCED 5-8); L_i the rest of employment
##    s_i  gross fixed capital formation / gross value added, current prices
##         (NL32, NL34, NL35, NL36 in 2000-2009: s of 2010 times the national change)
##    n^L_i natural change of population / average population
##  2023 is the last year of data: later years in ARDECO are projections. The
##  education share is missing in some years for 19 regions, created or changed by
##  NUTS 2024: a missing year takes the nearest year of the same region, times the
##  change of the national share between the two years. A missing national year
##  (Croatia 2000-2001) takes the nearest national year.
##  Estimates (Section 6.1):
##    alpha, beta of eq:prod with constant returns, log(Y/H) = a + alpha log(K/H)
##      + beta log(L/H), on the panel, with year, country and year, region and year
##      effects; and with alpha fixed at the capital share (one minus compensation of
##      employees, scaled up to all employment, over gross value added). Main case:
##      alpha from the share, beta with country and year effects.
##    delta: consumption of fixed capital over the capital stock, EU, 2000-2023, one
##      value for all regions.
##    A_i = Y/(K^alpha L^beta H^(1-alpha-beta)) with these alpha, beta.
##  Moran's I on the means over 2000-2023: five nearest centroids
##  (main), contiguity (queen), the year 2019 alone, residuals on country dummies
##  (lm.morantest), share of the variance explained by the country; check with the
##  3, 8 and 10 nearest.
##  Writes data/panel.rds, data/regions.rds, results/data.txt, results/estimates.csv
###############################################################################
suppressMessages({library(dplyr); library(sf); library(spdep); library(sandwich)})
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
data_dir <- file.path(here, "..", "data")
res_dir  <- file.path(here, "..", "results")
dir.create(res_dir, showWarnings = FALSE)

years <- 2000:2023
eu27 <- c("AT", "BE", "BG", "CY", "CZ", "DE", "DK", "EE", "EL", "ES", "FI", "FR", "HR", "HU",
          "IE", "IT", "LT", "LU", "LV", "MT", "NL", "PL", "PT", "RO", "SE", "SI", "SK")
outermost <- c("FRY1", "FRY2", "FRY3", "FRY4", "FRY5", "PT20", "PT30", "ES70")
africa <- c("ES63", "ES64")                  # Ceuta, Melilla

## ---- the regions ------------------------------------------------------------
geo <- readRDS(file.path(data_dir, "geo.rds")) |>
  filter(CNTR_CODE %in% eu27, !NUTS_ID %in% c(outermost, africa)) |> arrange(NUTS_ID)
ids <- geo$NUTS_ID

## ---- data ---------------------------------------------------------------------
rd <- function(v) readRDS(file.path(data_dir, paste0(v, ".rds")))
pick <- function(d, name) d |> filter(NUTSCODE %in% ids, YEAR %in% years) |>
  select(NUTSCODE, YEAR, VALUE) |> rename(!!name := VALUE)
tot <- function(d) d |> filter(AGE == "TOTAL", SEX == "TOTAL")
pli2020 <- with(filter(rd("PPP"), LEVEL == 0, YEAR == 2020), setNames(VALUE, NUTSCODE))

# education share, with the missing years filled from the nearest year and the national change
tert_n <- rd("RPDTN0") |> filter(ISCED11 == "ED5-8", SEX == "TOTAL", AGE == "Y25-64") |>
  select(cn = NUTSCODE, YEAR, tc = VALUE)
tert <- rd("RPDTN") |> filter(ISCED11 == "ED5-8", NUTSCODE %in% ids, YEAR %in% years) |>
  select(NUTSCODE, YEAR, tert = VALUE) |> filter(!is.na(tert))
filled <- expand.grid(NUTSCODE = ids, YEAR = years, stringsAsFactors = FALSE) |>
  mutate(cn = substr(NUTSCODE, 1, 2)) |> left_join(tert, by = c("NUTSCODE", "YEAR")) |>
  group_by(NUTSCODE) |> group_modify(function(d, k) {
    have <- d$YEAR[!is.na(d$tert)]
    d$imputed <- is.na(d$tert)
    for (r in which(d$imputed)) {
      y0 <- have[which.min(abs(have - d$YEAR[r]))]
      tc <- function(y) { tn <- tert_n[tert_n$cn == d$cn[r] & !is.na(tert_n$tc), ]   # nearest national year
        tn$tc[which.min(abs(tn$YEAR - y))] }
      d$tert[r] <- d$tert[d$YEAR == y0] * tc(d$YEAR[r]) / tc(y0)
    }
    d }) |> ungroup() |> select(NUTSCODE, YEAR, tert, imputed)

panel <- pick(rd("SOVGE"), "Y") |>
  inner_join(pick(rd("ROKND"), "K"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(pick(rd("SOKCT"), "CFC"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(pick(rd("SNETD"), "E"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(pick(rd("SNWTD"), "Emp"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(pick(filter(rd("SUVGE"), UNIT == "MIO_EUR"), "Ynom"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(pick(filter(rd("RUIGT"), UNIT == "MIO_EUR"), "I"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(pick(filter(rd("RUWCD"), UNIT == "MIO_EUR"), "W"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(pick(rd("SNPTD"), "P"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(pick(tot(rd("SNPNN")), "N"), by = c("NUTSCODE", "YEAR")) |>
  inner_join(filled, by = c("NUTSCODE", "YEAR")) |>
  mutate(cn = substr(NUTSCODE, 1, 2), pli = pli2020[cn] / 100,
         Y = Y / pli, K = K / pli, CFC = CFC / pli,   # euro of 2020 at EU prices
         H = E * tert / 100, L = E - H,
         s = I / Ynom, n = N / P,
         lshare = W / Emp * E / Ynom,                  # labour share, self-employed paid as employees
         y = Y / E) |>
  arrange(NUTSCODE, YEAR)
stopifnot(nrow(panel) == length(ids) * length(years), !anyNA(panel))

# NUTS 2024 split the investment of four Dutch regions badly before 2010 (NL34 invests 2.7
# times its value added, NL36 0.03; the national total is regular): there s of 2000-2009 is
# s of 2010 times the change of the national s, as for the missing education shares
nl_bad <- c("NL32", "NL34", "NL35", "NL36")
s_nl <- panel |> filter(cn == "NL") |> group_by(YEAR) |> summarise(snl = sum(I) / sum(Ynom))
panel <- panel |> left_join(s_nl, by = "YEAR") |> group_by(NUTSCODE) |>
  mutate(s_fixed = NUTSCODE %in% nl_bad & YEAR < 2010,
         s = ifelse(s_fixed, s[YEAR == 2010] * snl / snl[YEAR == 2010], s)) |>
  ungroup() |> select(-snl)

## ---- the Cobb-Douglas -----------------------------------------------------------
pdat <- panel |> mutate(yh = log(Y / H), kh = log(K / H), lh = log(L / H))
fits <- list(year    = lm(yh ~ kh + lh + factor(YEAR), pdat),
             country = lm(yh ~ kh + lh + factor(cn) + factor(YEAR), pdat),
             region  = lm(yh ~ kh + lh + factor(NUTSCODE) + factor(YEAR), pdat))
est <- do.call(rbind, lapply(names(fits), function(k) { f <- fits[[k]]
  se <- sqrt(diag(vcovCL(f, cluster = ~NUTSCODE)))[c("kh", "lh")]
  data.frame(spec = k, alpha = coef(f)[["kh"]], se_alpha = se[["kh"]],
             beta = coef(f)[["lh"]], se_beta = se[["lh"]],
             gamma = 1 - coef(f)[["kh"]] - coef(f)[["lh"]], r2 = summary(f)$r.squared, nobs = nobs(f)) }))
alpha_share <- 1 - with(panel, sum(lshare * Ynom) / sum(Ynom))
# alpha fixed at the capital share, beta from log(Y/H) - alpha log(K/H) = a + beta log(L/H)
pdat$z <- pdat$yh - alpha_share * pdat$kh
cfits <- list(year    = lm(z ~ lh + factor(YEAR), pdat),
              country = lm(z ~ lh + factor(cn) + factor(YEAR), pdat),
              region  = lm(z ~ lh + factor(NUTSCODE) + factor(YEAR), pdat))
est <- rbind(est, do.call(rbind, lapply(names(cfits), function(k) { f <- cfits[[k]]
  data.frame(spec = paste0(k, ", alpha from shares"), alpha = alpha_share, se_alpha = NA,
             beta = coef(f)[["lh"]], se_beta = sqrt(diag(vcovCL(f, cluster = ~NUTSCODE)))[["lh"]],
             gamma = 1 - alpha_share - coef(f)[["lh"]], r2 = summary(f)$r.squared, nobs = nobs(f)) })))
alpha <- alpha_share; beta <- unname(coef(cfits$country)["lh"]); gamma <- 1 - alpha - beta
stopifnot(alpha > 0, beta > 0, gamma > 0)

## ---- technology, depreciation ----------------------------------------------------
panel <- panel |> mutate(A = Y / (K^alpha * L^beta * H^gamma))
delta <- with(panel, sum(CFC) / sum(K))          # EU, 2000-2023, weights: capital
delta_y <- panel |> group_by(YEAR) |> summarise(d = sum(CFC) / sum(K)) |> pull(d)

regional <- function(yrs) panel |> filter(YEAR %in% yrs) |> group_by(NUTSCODE) |>
  summarise(A = mean(log(A)), s = mean(s), n = mean(n),
            K = mean(log(K)), L = mean(log(L)), y = mean(log(y)), .groups = "drop")
g   <- geo |> inner_join(regional(years), by = c("NUTS_ID" = "NUTSCODE"))
g19 <- geo |> inner_join(regional(2019),  by = c("NUTS_ID" = "NUTSCODE"))
stopifnot(identical(g$NUTS_ID, ids))

## ---- Moran's I ---------------------------------------------------------------------
cent <- st_centroid(st_geometry(geo))
W <- list(knn5  = nb2listw(knn2nb(knearneigh(cent, k = 5)), style = "W"),
          queen = nb2listw(suppressWarnings(poly2nb(geo, queen = TRUE)), style = "W",
                           zero.policy = TRUE))
moran_t <- function(v, w = "knn5") {
  m <- moran.test(v, W[[w]], zero.policy = TRUE, randomisation = TRUE)
  c(I = unname(m$estimate[1]), p = m$p.value) }
within <- function(v) { m <- lm.morantest(lm(g[[v]] ~ g$CNTR_CODE), W$knn5)
  c(I = unname(m$estimate[1]), E = unname(m$estimate[2]), p = m$p.value) }
vars <- c("A", "s", "n", "K", "L")
tab <- do.call(rbind, lapply(vars, function(v) data.frame(
  var = v, stat = c("I", "p"),
  knn5 = moran_t(g[[v]]), queen = moran_t(g[[v]], "queen"), y2019 = moran_t(g19[[v]]),
  within = within(v)[c("I", "p")],
  r2_country = summary(lm(g[[v]] ~ g$CNTR_CODE))$r.squared)))
knn_check <- sapply(c(3, 8, 10), function(k) {
  wk <- nb2listw(knn2nb(knearneigh(cent, k = k)), style = "W")
  sapply(vars, function(v) moran.test(g[[v]], wk)$estimate[1]) })
dimnames(knn_check) <- list(vars, paste0("k", c(3, 8, 10)))

## ---- save ------------------------------------------------------------------------------
saveRDS(panel, file.path(data_dir, "panel.rds"))
saveRDS(list(geo = g, ids = ids, cent = cent, alpha = alpha, beta = beta, gamma = gamma,
             delta = delta, est = est, alpha_share = alpha_share),
        file.path(data_dir, "regions.rds"))
write.csv(est, file.path(res_dir, "estimates.csv"), row.names = FALSE)

sink(file.path(res_dir, "data.txt"))
cat("ARDECO 2024, EU27 NUTS 2 (NUTS 2024) without outermost regions, Ceuta and Melilla:", length(ids), "regions,",
    min(years), "-", max(years), "\n")
imp <- panel |> filter(imputed) |> count(NUTSCODE)
cat("Education share filled in", nrow(imp), "regions,", sum(imp$n), "region-years of",
    nrow(panel), "\n")
cat("Queen: regions without neighbours:", sum(card(W$queen$neighbours) == 0), "\n\n")
cat("Cobb-Douglas, log(Y/H) on log(K/H), log(L/H), SE clustered by region:\n")
print(format(est, digits = 3), row.names = FALSE)
cat("\nalpha from the labour share (1 - adjusted labour share, EU, 2000-2023):", round(alpha_share, 3),
    "; by year: range", round(range(1 - tapply(panel$lshare * panel$Ynom, panel$YEAR, sum) /
                                      tapply(panel$Ynom, panel$YEAR, sum)), 3), "\n")
cat("Main: alpha", round(alpha, 3), " beta", round(beta, 3), " gamma", round(gamma, 3), "\n")
cat("delta (CFC / K, EU, 2000-2023):", round(delta, 4), " by year: range", round(range(delta_y), 4), "\n")
cat("s_i: median", round(median(g$s), 3), " range", round(range(g$s), 3),
    "; EU (sum I / sum Y):", round(with(panel, sum(I) / sum(Ynom)), 3), "\n")
cat("n_i (per thousand): median", round(1000 * median(g$n), 2), " range", round(1000 * range(g$n), 1),
    "; EU (sum N / sum P):", round(1000 * with(panel, sum(N) / sum(P)), 2), "\n\n")
cat("Moran's I and p-value, means over 2000-2023 (y2019: 2019 alone):\n")
print(format(tab, digits = 3), row.names = FALSE)
cat("\nWithin countries, expected I without pattern:", round(within("A")["E"], 3), "\n")
cat("\nMoran's I with the 3, 8 and 10 nearest neighbours:\n"); print(round(knn_check, 3))
cat("\nCorrelation of log K_i and log L_i (means):", round(cor(g$K, g$L), 2), "\n")
sink()
cat(readLines(file.path(res_dir, "data.txt")), sep = "\n")
