###############################################################################
##  download.R  --  Chapter 6: data from ARDECO and the map of the regions
##
##  Downloads from the ARDECO database (version 2024, R package ARDECO) the
##  series used by data.R and saves each one in data/<code>.rds. NUTS 2 regions,
##  except the national price level and the national education shares. Also
##  saves the NUTS 2024 map of the regions (giscoR) in data/geo.rds. A file
##  already saved is not downloaded again: delete data/ to download everything.
###############################################################################
suppressMessages({library(ARDECO); library(giscoR)})
here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
        error = function(e) getwd())
if (is.na(here)) here <- getwd()
data_dir <- file.path(here, "..", "data")
dir.create(data_dir, showWarnings = FALSE)

get <- function(var, level = "2", file = var, ...) {
  f <- file.path(data_dir, paste0(file, ".rds"))
  if (file.exists(f)) return(invisible())
  saveRDS(ardeco_get_dataset_data(var, version = "2024", level = level, ...), f)
}
get("SOVGE", unit = "MIO_EUR2020")   # gross value added, constant 2020 prices
get("ROKND", unit = "MIO_EUR2020")   # capital stock, constant 2020 prices
get("SOKCT", unit = "MIO_EUR2020")   # consumption of fixed capital, constant 2020 prices
get("SUVGE")                         # gross value added, current prices
get("RUIGT")                         # gross fixed capital formation, current prices
get("RUWCD")                         # compensation of employees, current prices
get("SNETD")                         # employment, workplace based (thousands)
get("SNWTD")                         # employees, workplace based (thousands)
get("SNPTD")                         # average annual population
get("SNPNN")                         # natural change of population (births - deaths)
get("RPDTN")                         # population 25-64 by education, per cent
get("RPDTN", level = "0", file = "RPDTN0")   # the same, national
get("PPP", level = "0")              # national price level index, EU27 = 100

f <- file.path(data_dir, "geo.rds")
if (!file.exists(f))
  saveRDS(gisco_get_nuts(year = 2024, nuts_level = 2, resolution = "20", epsg = 3035), f)
