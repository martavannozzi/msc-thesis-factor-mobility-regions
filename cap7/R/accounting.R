###############################################################################
##  accounting.R  --  Chapter 7: the share of technology in the data, without the model
##
##  Growth accounting across regions, 2000 and 2023. From the production function,
##    log y_i = log A_i + alpha log(K_i/P_i) + beta log(L_i/P_i) + gamma log(H_i/P_i),
##  the variance of log y_i splits into the covariance of each term with log y_i.
##  The share of technology is cov(log A_i, log y_i)/var(log y_i). It takes capital as
##  it is in the data, while the counterfactual of Chapter 7 lets capital move.
##  Reads the data of Chapter 6 (cap6/real/data). Writes results/accounting.txt.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
cap6 <- file.path(here, "..", "..", "cap6", "real")
reg <- readRDS(file.path(cap6, "data", "regions.rds")); panel <- readRDS(file.path(cap6, "data", "panel.rds"))
ids <- reg$ids; a <- reg$alpha; b <- reg$beta; g <- 1 - a - b
out <- t(sapply(c(2000, 2023), function(yr) {
  p <- panel[panel$YEAR == yr, ]; p <- p[match(ids, p$NUTSCODE), ]
  ly <- log(p$Y / p$E)
  terms <- cbind(A = log(p$Y / (p$K^a * p$L^b * p$H^g)), K = a * log(p$K / p$E),
                 L = b * log(p$L / p$E), H = g * log(p$H / p$E))
  stopifnot(max(abs(rowSums(terms) - ly)) < 1e-10)
  c(year = yr, apply(terms, 2, function(v) cov(v, ly) / var(ly)), R2_A = summary(lm(ly ~ terms[, "A"]))$r.squared)
}))
sink(file.path(here, "..", "results", "accounting.txt"))
cat("Share of the variance of log y_i that goes to each term of the production function,\n",
    "cov(term, log y)/var(log y), across the", length(ids), "regions; R2_A: R squared of log y on log A\n")
print(round(out, 3))
sink()
cat(readLines(file.path(here, "..", "results", "accounting.txt")), sep = "\n")
