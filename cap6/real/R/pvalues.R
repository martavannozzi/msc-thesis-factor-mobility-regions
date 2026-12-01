###############################################################################
##  pvalues.R  --  Chapter 6: p-values of the changes of Moran's I
##
##  From the draws of uncertainty.R (paired block bootstrap and forecast scenarios).
##  p-value: twice the share of draws where the change has the opposite sign.
##  Corrected p-value: the same on the basic draws 2 * estimate - draw, which remove a
##  shift of the draws away from the run. Significant if both < 0.05, borderline if
##  they disagree. Changes 2000-2040 of each model, differences from M0 in 2040, and
##  changes 2000-2023 of the data. Writes results/pvalues.csv.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
setwd(file.path(here, "..", "results"))
u <- readRDS("uncertainty.rds"); sc <- u$sc_comb; I <- u$I_cen; bd <- u$boot_dat
p_pct <- function(d) 2 * min(mean(d <= 0), mean(d >= 0))
p_bas <- function(d, est) { b <- 2 * est - d; 2 * min(mean(b <= 0), mean(b >= 0)) }
out <- NULL
add <- function(lab, d, est) out <<- rbind(out, data.frame(test = lab, est = round(est, 3), p_pct = round(p_pct(d), 3), p_basic = round(p_bas(d, est), 3)))
for (cs in c("common", "n_i.s_i")) {
  for (v in c("L", "K", "y")) for (m in c("M0", "M1", "M2"))
    add(paste(cs, v, m, "2040-2000"), sc[, "2040", v, m, cs] - sc[, "2000", v, m, cs], I["2040", v, m, cs] - I["2000", v, m, cs])
  for (v in c("L", "K", "y")) for (m in c("M1", "M2"))
    add(paste(cs, v, m, "-M0 2040"), sc[, "2040", v, m, cs] - sc[, "2040", v, "M0", cs], I["2040", v, m, cs] - I["2040", v, "M0", cs]) }
for (v in c("L", "K", "y")) add(paste("data", v, "2023-2000"), bd[, "2023", v] - bd[, "2000", v], u$I_dat["2023", v] - u$I_dat["2000", v])
out$class <- ifelse(out$p_pct < 0.05 & out$p_basic < 0.05, "significant", ifelse(out$p_pct >= 0.05 & out$p_basic >= 0.05, "not", "borderline"))
print(out, row.names = FALSE)
write.csv(out, "pvalues.csv", row.names = FALSE)
