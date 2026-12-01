###############################################################################
##  phiL.R  --  Chapter 6, from 2000: the check against 2023 with less mobility
##              of labour
##
##  The runs of runs.R use phi_L = 0.2 of Table tab:param. Here the same runs, g_A = 0,
##  up to 2023 only, with phi_L = 0.02, for M0, M1, M2 and both cases. A test of
##  sensitivity, not an estimate: phi_L is chosen by looking at the same years it is
##  checked on. R2 of the changes 2000-2023 as in compare.R.
##  Writes results/phiL.csv and phiL.txt.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
data_dir <- file.path(here, "..", "data"); res_dir <- file.path(here, "..", "results")
source(file.path(here, "grid.R"))
source(file.path(here, "model_distance.R"))

inp <- readRDS(file.path(res_dir, "inputs.rds"))
panel <- readRDS(file.path(data_dir, "panel.rds"))
D <- readRDS(file.path(data_dir, "D.rds"))$D
ids <- inp$ids; N <- length(ids)
alpha <- inp$alpha; beta <- inp$beta; gamma <- 1 - alpha - beta; delta <- inp$delta
K0 <- inp$K0; L0 <- inp$L0; H0 <- inp$H0; A0 <- inp$A0
phiL <- 0.02                                           # in place of 0.2

yr <- function(y, v) { p <- panel[panel$YEAR == y, ]; p[[v]][match(ids, p$NUTSCODE)] }
sh <- function(a, b) log((b / sum(b)) / (a / sum(a)))
dK <- sh(yr(2000, "K"), yr(2023, "K")); dL <- sh(yr(2000, "L"), yr(2023, "L"))
dY <- sh(yr(2000, "Y") / yr(2000, "E"), yr(2023, "Y") / yr(2023, "E"))
r2 <- function(d, s) 1 - sum((d - s)^2) / sum(d^2)

tab <- do.call(rbind, lapply(names(inp$cases), function(cs) do.call(rbind, lapply(c("M0", "M1", "M2"), function(m) {
  x <- run_T(23, m, mu = 2, s = inp$cases[[cs]]$s, n = inp$cases[[cs]]$n, gA = 0, Ap = inp$Ap, Hp = inp$Hp)
  data.frame(case = cs, model = m, r2L = r2(dL, sh(x$L[, 1], x$L[, 24])), r2K = r2(dK, sh(x$K[, 1], x$K[, 24])),
             r2Y = r2(dY, sh(x$y[, 1], x$y[, 24])))
}))))
write.csv(tab, file.path(res_dir, "phiL.csv"), row.names = FALSE)
sink(file.path(res_dir, "phiL.txt"))
cat("Check against 2023 with phi_L = 0.02 (runs.R: 0.2), g_A = 0, R2 of the changes 2000-2023\n")
print(format(tab, digits = 2), row.names = FALSE)
sink()
cat(readLines(file.path(res_dir, "phiL.txt")), sep = "\n")
