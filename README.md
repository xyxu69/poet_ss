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
| `empirical.R` | Portfolio experiment | 5, 6, S3, S4 |
| `common.R` | Shared functions and task settings; loaded automatically | — |

The other folders are supporting material: `supplement/` contains installation, data preparation, validation and historical reference tables; `previous_version/` contains the original repository code.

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

Repeat the same command to resume that request. Results go to `outputs/<task>/` by default; complete simulation summaries are under `results/combined`. Source, configuration and sample identities are checked before reuse and aggregation. Use a new output directory when changing code or settings, including when moving from the preceding modular release to this six-file release.

## Empirical data

```sh
Rscript --vanilla empirical.R --run --mode=audit-data --out=outputs/data_audit
Rscript --vanilla empirical.R --run --mode=portfolio --out=outputs/empirical
```

The local complete package contains the reviewed data in `data/empirical/`. The public GitHub release supplies the [data preparation code and instructions](supplement/data_preparation/README.md), including the export-query generator and the original construction rules. It does not add the new licensed WRDS/CRSP/Compustat observations. Obtain the appropriate data access before rebuilding the inputs; the code license does not grant data rights.

The two data archives formerly in `previous_version/` were backed up locally and removed from the current file tree. Git history is preserved, so earlier commits can still contain those historical files.

## Results and validation

All methods in a simulation replication use the same generated sample. Numerical methods, tuning grids, validation splits and seeds are preserved from the preceding unified implementation; the six-file organization changes loading and execution paths. Table S2 reuses the SS precision fit and tuning from Table 3.

[Validation details](supplement/VALIDATION.md) describe the checks and their scope. The [reference tables](supplement/reference/README.md) retain historical manuscript results; they are not presented as a new full run of this release. Small equivalence checks do not certify that all formal experiments have been rerun, or guarantee bitwise identity across different R/BLAS environments.

## License and citation

The code uses the [MIT license](LICENSE). Data remain subject to their providers' terms. [Citation metadata](supplement/CITATION.cff) and the [table-to-code map](supplement/TABLE_CODE_MAP.csv) are in `supplement/`.
