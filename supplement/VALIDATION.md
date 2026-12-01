# Validation of the six-file distribution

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

These checks establish equivalence and functional integrity for the cases tested. They are **not** a rerun of every formal simulation repetition or all empirical portfolio fits. No cloud CI run is claimed. Detailed counts and the tested source hashes are in [validation_summary.json](validation_summary.json).
