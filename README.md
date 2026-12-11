# High-Dimensional Matrix Estimation through Elliptical Factor Models

R code for the paper by **Xinyue Xu, Huifang Ma, Hongfei Wang, and Long Feng**.

## Start here

There are **six R files for running the experiments**. Choose one of the five task scripts; it automatically loads `common.R`. Keep these six files together. Simulation runs need only these files and the required R packages. The empirical experiment additionally needs the licensed data described below.

| Script | Experiment | Paper tables |
| --- | --- | --- |
| `scatter.R` | Scatter matrix estimation | 1 |
| `covariance.R` | Covariance matrix estimation | 2 |
| `precision.R` | Precision matrices and supplementary SS targets | 3, S1, S2 |
| `factor.R` | Factor-number selection | 4 |
| `empirical.R` | Portfolio experiment | 5, 6, S3–S5 |
| `common.R` | Shared functions and task settings; loaded automatically | — |

The `supplement/` folder contains installation, data preparation, computational checks, and the manuscript results.

## Run

Use R with `jsonlite`, `digest`, `pcaPP`, `glasso`, and `glassoFast` installed. The original Linux runs used R 4.4.3; local checks used R 4.5.1. For the recorded package versions:

```sh
Rscript --vanilla supplement/install_dependencies.R --install
```

This explicitly installs recorded CRAN source packages if necessary. Source installation requires suitable compiler tools (including Rtools on Windows); omit `--install` to check installed versions only. The package list is in [supplement/DEPENDENCY_VERSIONS.csv](supplement/DEPENDENCY_VERSIONS.csv).

From the project folder:

```sh
Rscript --vanilla scatter.R --check
Rscript --vanilla scatter.R --run --workers=4
Rscript --vanilla covariance.R --run --workers=4
Rscript --vanilla precision.R --run --workers=4
Rscript --vanilla factor.R --run --workers=4
```

In RStudio, set the working directory to this folder and use the R console:

```r
source("common.R", encoding = "UTF-8")
paper_main("scatter", c("--run", "--workers=4"))
```

Replace `scatter` with `covariance`, `precision`, `factors`, or `empirical` for the other experiments.

`--check` does not fit models. `--run` starts the formal experiment: 100 replications per scenario for matrix experiments, and 1,000 per scenario and dimension for factor-number selection. Choose `--workers` for your CPU and memory allocation; each worker uses one BLAS thread. Running a task without arguments prints its help.

To run one formal-size replication in a separate output folder:

```sh
Rscript --vanilla precision.R --run --scenarios=normal --rep-ids=1 --workers=1 --out=outputs/precision_one
```

Repeat the same command to resume that request. Results go to `outputs/<task>/` by default; complete simulation summaries are under `results/combined`. Source, configuration and sample identities are checked before reuse and aggregation. Use a new output directory when changing code or settings.

## Empirical data

```sh
Rscript --vanilla empirical.R --run --mode=audit-data --out=outputs/data_audit
Rscript --vanilla empirical.R --run --mode=portfolio --out=outputs/empirical
```

The public repository provides [data preparation code and instructions](supplement/data_preparation/README.md), including the export-query generator and input-construction rules. Obtain the required licensed WRDS/CRSP/Compustat data and follow these instructions before running the empirical experiment. The code license does not grant data rights.

## Results

All methods in a simulation replication use the same generated sample. For covariance estimation, `covariance.R` generates one sample and one pair of randomized five-fold partitions per replication, then fits TME, IPSN, FLW, and SAMPLE using those same observations and actual training/validation indices. TME and IPSN also use these partitions for both shape and scale selection. Each method retains its own validation loss, tuning grid, and training-only nuisance estimation. Table S2 reuses the SS precision fit and tuning from Table 3.

The simulation and portfolio results reported in the manuscript were generated using the experiment implementations provided in this repository. The [results documentation](supplement/reference/README.md) links the manuscript tables, [individual simulation results](supplement/reference/replications/), the Scenario III paired-error summary, and [full-precision portfolio summaries](supplement/reference/README.md#full-precision-empirical-summaries). See [experiment details](supplement/VALIDATION.md) for the completed runs and computational checks.

## License and citation

The code uses the [MIT license](LICENSE). Data remain subject to their providers' terms. [Citation metadata](supplement/CITATION.cff) and the [table-to-code map](supplement/TABLE_CODE_MAP.csv) are in `supplement/`.
