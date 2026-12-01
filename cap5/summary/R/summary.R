###############################################################################
##  summary.R  --  Chapter 5, Section 5.4: summary of the chapter
##
##  Runs nothing. Reads the runs saved by the scripts of Sections 5.2-5.3
##  (common, n_i.s_i: results/*.rds) and computes the same measures for
##  every section and model, g_A = 0, mu_L = mu_K = 2:
##    largest gap of the capital and labour shares from M0 at the end, in logs
##    (common rates: from the closed form eq:fclosed, eq:dclosedK/L);
##    Moran's I of the labour shares; the level (H/L^eff)/(H/L);
##    largest change of the shares over the last 50 periods (has the model settled?);
##    half-life of the labour shares; labour and capital lost per period at the end.
##  M1 is taken at T = 3000 with both rates different, where its section ran it that long;
##  with common rates it is taken at T = 600, where it is still moving.
###############################################################################
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
res_dir <- file.path(here, "..", "results")
source(file.path(here, "..", "..", "..", "grid.R"))
source(file.path(here, "..", "..", "model_distance.R"))
rd <- function(sec, f) readRDS(file.path(here, "..", "..", sec, "results", f))

## the run at the end of each model, section by section
co <- rd("common", "runs.rds")$runs[models]
ns <- rd("n_i.s_i", "runs.rds")[models];  ns$M1 <- rd("n_i.s_i", "runs_long.rds")$M1
sections <- list(common = co, n_i.s_i = ns)

last <- function(x) ncol(x$piK)
measures <- function(sec, runs) {
  ## target of the gaps: the closed form with common rates, M0 at its end otherwise
  tK <- if (sec == "common") pi_eq(runs$M0$psi[, 1]) else runs$M0$piK[, last(runs$M0)]
  tL <- if (sec == "common") pi_eq(runs$M0$psi[, 1]) else runs$M0$piL[, last(runs$M0)]
  t(sapply(models, function(m) { x <- runs[[m]]; k <- last(x)
    end_L <- if (sec == "common") tL else x$piL[, k]
    c(T_end = k - 1,
      gapK = max(abs(log(x$piK[, k] / tK))), gapL = max(abs(log(x$piL[, k] / tL))),
      moranL = moran(x$piL[, k]), level = x$HLe[k] / x$HL[k],
      settle = max(abs(log(x$piK[, k] / x$piK[, k - 50])), abs(log(x$piL[, k] / x$piL[, k - 50]))),
      half_life_L = half_life(apply(abs(log(x$piL / end_L)), 2, max)),
      lossL_pc = 100 * (x$lossL[k] - x$lossL[k - 1]) / x$Let[k],
      lossK_pc = 100 * (x$lossK[k] - x$lossK[k - 1]) / x$Kt[k])
  }))
}
tab <- do.call(rbind, lapply(names(sections), function(s)
  data.frame(section = s, model = models, measures(s, sections[[s]]), row.names = NULL)))
write.csv(tab, file.path(res_dir, "summary.csv"), row.names = FALSE)

sink(file.path(res_dir, "summary.txt"))
cat("summary of Chapter 5, g_A = 0, mu_L = mu_K = 2 (M1 at T = 3000 except with common rates)\n\n")
print(tab, digits = 3, row.names = FALSE)
sink()
cat(readLines(file.path(res_dir, "summary.txt")), sep = "\n")
