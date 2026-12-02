# Validation of the six-file distribution

## Shared-partition covariance implementation

The covariance entry generates each observation matrix once and creates one pair of randomized five-fold partitions before fitting the four methods. Those actual row indices are passed explicitly to all four fits. TME and IPSN use the same outer indices for angular shape selection and radial-scale selection. Internal pilots use only their supplied training subsets. Each method retains its stated loss, candidate grids, and feasibility rules.

The manuscript covariance reference contains 400 complete cases: four scenarios with 100 replications each (`n=250, d=500, m=3`). All 4,800 individual error values are finite, and the 400 sets of actual outer indices were checked for agreement across methods. All 48 means and sample standard deviations were independently recomputed; table ordering and all 12 bold minima were checked before rounding.

Current implementation checks and source hashes are recorded under `shared_partition_covariance` and `source_sha256` in [validation_summary.json](validation_summary.json). They include numerical comparisons against the original fitting functions supplied with the same covariance seed, and an integrated run that creates data and partitions before fitting every method.

The current numerical regression compared 30 method fits across normal and heavy-tailed samples, covering 6,566,030 numeric values, including nested pilot selections; the maximum difference was zero. An isolated two-worker covariance run produced 24 error rows, eight parameter rows, and 12 independently recomputed summary rows. All eight stored fits used the expected shared observation and outer-partition hashes within each replication. Resume and aggregation-only checks preserved checkpoints and results. Invalid or mixed fold records were rejected.

## Earlier layout validation

The six-file layout was checked against the preceding modular implementation on Windows with R 4.5.1. The packaging change preserves the statistical procedures and embedded experiment profiles.

| Check | Result |
|---|---|
| Function definitions | All 191 existing functions compared: 186 have identical arguments and parsed bodies; the five changed functions concern source identity, loading, parallel execution, or empirical input/output. |
| Configurations | All five embedded profiles are identical to their preceding configurations. |
| Numerical regression | 30 method pairs across scatter, covariance, and precision, using normal data with `n=60, d=24` and t(2.2) data with `n=40, d=60`. All 27,400 numerical components (6,518,444 values) agree exactly, including estimates, selected parameters, CV scores, internal pilot selections, and reported errors. |
| Factor selectors | Spatial medians, signs, matrices, spectra, and ER/GR selections agree exactly on both shared samples. |
| Six-file isolation | All five public entry checks succeed from another working directory with only the six runtime files present. Two actual PSOCK workers complete two precision-plus-hybrid repetitions: 94 error rows, 16 parameter rows, 2,400 CV rows, and 47 independently recomputed summary rows. |
| SS reuse and integrity | The main SS precision fit and S2 fit are identical, including their CV records. Altered sample hashes, selected parameters, or CV scores are rejected. Missing CV records or score columns are also rejected. |
| Resume and aggregation | Verified completed checkpoints and worker logs remain unchanged on resume; aggregation-only mode reproduces the same result files. |
| Empirical path | A small TME portfolio fit (`n=540, d=6`) retains the complete temporal tuning rules and agrees exactly in selected parameters, shape, precision, and weights. The private data audit covers all 228 months, matches the preceding audit summary, and reports no unresolved cells. |

The original and new numerical runs used **separate R processes**. Each pair received the same stored input matrix, whose serialized content hash was checked before and after fitting. The official CV grids and fold counts were retained; only the dimensions and number of repetitions were reduced. Runtime measurements alone were excluded from numerical equality comparisons.

## Run the independent smoke check

From the repository root:

```sh
Rscript --vanilla supplement/install_dependencies.R
Rscript --vanilla supplement/smoke.R
```

The first command only checks installed dependencies. The smoke check creates synthetic data, fits all six precision methods plus S1/S2 and all four covariance methods, and checks shared samples, matrix validity, and SS reuse. It needs neither the preceding code package nor licensed empirical data. It leaves the six runtime files and embedded formal configurations unchanged. An optional `--report=PATH` writes a JSON report.

The checks above verify numerical equivalence and functional integrity for the specified test cases. Detailed test counts, settings, and source hashes are recorded in [validation_summary.json](validation_summary.json).

## Empirical reference-table synchronization

The empirical reference tables and table-to-code map now follow the current supplement: Table S3 uses one factor, Table S4 uses two factors, and Table S5 uses three factors. The one-factor CSV is copied from the saved formal aggregate results; the two- and three-factor CSVs retain their contents under the corrected table numbers.

All five empirical reference CSVs (Tables 5, 6, and S3–S5) were checked against the saved risk and HAC-test aggregates and the current manuscript: all 588 printed risk values and significance-star strings agree. No estimator was refitted, and the six runtime R files are unchanged. The check is recorded under `empirical_reference_sync_20261202` in [validation_summary.json](validation_summary.json).
