# Frictional Factor Mobility and the Regional Distribution of Economic Activity

R code of the simulations of my MSc thesis, University of Pisa, Department of
Economics and Management, academic year 2025/2026.

The thesis studies a growth model with many regions, where capital and unskilled
labour move between regions in answer to differences in their prices. The code
solves the model numerically, first on an artificial economy of 225 regions and
then on the 234 NUTS 2 regions of the European Union.

## Contents

The folders are named after the chapters of the thesis: `cap` is short for
*capitolo*, chapter in Italian.

| Folder | Chapter of the thesis | What it does |
|---|---|---|
| `grid.R` | 3 and 5, maps of 6 and 7 | Position of the 225 regions on a 15 x 15 grid, maps of the shares, Moran's I |
| `cap3/` | 3, Numerical Analysis | The model without distance: common rates (`baseline`), saving rates and birth rates that differ between regions (`n_i.s_i`) |
| `cap5/` | 5, Numerical Analysis of Frictional Mobility | The model with a distance matrix: no distance (M0), friction on the flows (M1), loss on the way (M2) |
| `cap6/real/` | 6, European Regions | The three models on the NUTS 2 regions, 2000-2040, with the data of ARDECO |
| `cap7/` | 7, Counterfactuals on the European Regions | One fundamental at a time set to the value of the EU, 2000-2023 |

Each section has up to three folders:

- `R/`: the scripts. The comment at the top of each script lists the equations it
  uses and the results it checks, with the labels of the thesis.
- `results/`: the numbers quoted in the thesis, in `.csv` and `.txt`.
- `figures/`: the figures of the thesis, in `.png`. `cap5/summary/` has no
  figures.

`cap6/real/` also has `data/`, see the section Data.

`cap5/model_distance.R` holds the three models M0, M1, M2 and is loaded by every
script of `cap5/`. `cap6/real/R/model_distance.R` is its copy for the data: it
also takes rates and levels that change year by year. `cap6/real/R/grid.R` is
the same file as `grid.R`. `cap7/` reads the data, the model and `grid.R` from
`cap6/real/`.

## Requirements

macOS or Linux. Some scripts of Chapters 6 and 7 run on several cores with
`mclapply`, which does not work on Windows.

R 4.4 or later, with these packages:

```r
install.packages(c("deSolve", "sf", "spdep", "forecast", "dplyr", "sandwich",
                   "SpatialPack", "ARDECO", "giscoR"))
```

`ARDECO` and `giscoR` are needed only by `cap6/real/R/download.R`. The versions
used for the thesis are R 4.4.2, deSolve 1.42, sf 1.1.0, spdep 1.4.2,
forecast 9.0.2, dplyr 1.2.0, sandwich 3.1.1, SpatialPack 0.4.1, ARDECO 2.2.3,
giscoR 1.0.1.

## How to run

Run each script with `Rscript` from any folder: a script finds its own position
and writes in the `results/` and `figures/` next to it.

```sh
Rscript cap3/baseline/R/baseline.R
```

Inside a chapter the order matters, because later scripts read what earlier
scripts save. The chapters can be run in any order: what a chapter reads from
another one is already in the repository. The times are those of a laptop.

Chapter 3:

```sh
Rscript cap3/baseline/R/baseline.R   # about 3 minutes
Rscript cap3/n_i.s_i/R/n_i.s_i.R     # about 3 minutes
```

Chapter 5:

```sh
Rscript cap5/common/R/geography.R
Rscript cap5/common/R/common.R       # about 15 minutes
Rscript cap5/n_i.s_i/R/n_i.s_i.R
Rscript cap5/summary/R/summary.R
```

`cap5/n_i.s_i/R/n_i.s_i.R` reads the saving rates and the birth rates from
`cap3/n_i.s_i/results/cross_section.csv`.

Chapter 6:

```sh
Rscript cap6/real/R/download.R      # only to download the data again, see below
Rscript cap6/real/R/data.R
Rscript cap6/real/R/distance.R
Rscript cap6/real/R/runs.R          # under a minute
Rscript cap6/real/R/compare.R
Rscript cap6/real/R/maps.R
Rscript cap6/real/R/phiL.R
Rscript cap6/real/R/uncertainty.R   # about two hours
Rscript cap6/real/R/pvalues.R
Rscript cap6/real/R/checks.R
Rscript cap6/real/R/tests_figure.R
```

Chapter 7:

```sh
Rscript cap7/R/counterfactual.R     # under a minute
Rscript cap7/R/uncertainty.R
Rscript cap7/R/figures.R
Rscript cap7/R/accounting.R
```

`counterfactual.R` reads the data and the model of `cap6/real/`. If the runs of
`cap6/real/R/runs.R` are there, it also checks that its base run is the same.

The seeds are fixed in the scripts, so the runs give the same numbers again.

### Saved simulations

The scripts of Chapters 5, 6 and 7 save the simulations as `.rds` files in
`results/` and read them again at the next run, so a figure can be changed
without a new simulation. These files are large (about 400 MB) and are not in
the repository. The first run of a script writes them. To run a simulation
again, delete its `.rds` file. The scripts of Chapter 3 save no simulation and
run it every time.

`cap6/real/R/uncertainty.R` takes the number of bootstrap draws and of forecast
scenarios as arguments, for a quick test:

```sh
Rscript cap6/real/R/uncertainty.R 50 20   # default: 1000 500
```

A quick test writes over `uncertainty.rds`, `uncertainty.csv` and
`uncertainty.txt` in `cap6/real/results/`. It also leaves its scenarios in
`cap6/real/results/unc_cache/`, and they are not those of a full run. So delete
`unc_cache/` after a quick test, before the full run.

## Data

The data of Chapter 6 are in `cap6/real/data/`, so the results of the thesis
can be obtained again even if the source changes.

- Regional series: ARDECO database, version 2024, European Commission, Joint
  Research Centre, read with the R package `ARDECO`. One file for each series,
  named with the code of ARDECO (`SOVGE.rds`, `ROKND.rds`, ...). The codes are
  explained in `cap6/real/R/download.R`.
- Map of the regions: NUTS 2024, level 2, from GISCO, Eurostat, read with the R
  package `giscoR` (`geo.rds`). © EuroGeographics for the administrative
  boundaries.
- `panel.rds`, `regions.rds` and `D.rds` are built from these files by `data.R`
  and `distance.R`.

`download.R` does not download a file that is already there. To download
everything again, delete the files of the series and `geo.rds`. ARDECO is
revised over time, so a new download may give numbers a little different from
those of the thesis.

## Thesis

Marta Vannozzi, *Frictional Factor Mobility and the Regional Distribution of
Economic Activity*, MSc thesis, University of Pisa, academic year 2025/2026.
The text is in the ETD archive of the University of Pisa: [link to be added].

## License

The code is under the MIT License, see `LICENSE`.

The licence does not cover the data in `cap6/real/data/`. They belong to their
sources, listed in the section Data, and can be used again under the conditions
of those sources.

## Author

Marta Vannozzi
