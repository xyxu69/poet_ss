# Experiment details and computational checks

The simulation and portfolio results reported in the manuscript were generated using the experiment implementations provided in this repository. The completed experiments are summarized below.

## Completed experiments

| Experiment | Completed runs | Reported results |
| --- | --- | --- |
| Scatter estimation | All four scenarios, with 100 replications per scenario. | Table 1. |
| Covariance estimation | All four scenarios, with 100 replications per scenario: 400 cases and 1,600 method fits. | Table 2 and the covariance-loss diagnostics. |
| Precision estimation | All four scenarios, with 100 replications per scenario. | Tables 3, S1, and S2. Table S2 reuses the POET-SS fit and tuning from Table 3. |
| Factor-number selection | All four scenarios and four dimensions, with 1,000 replications per setting. | Table 4. |
| Portfolio analysis | All 228 months and 4,781 trading days. | Tables 5, 6, and S3–S5. |

Individual simulation errors, factor selections, and the Scenario III paired-error summary are available in the [simulation results](reference/README.md#individual-simulation-results). Unrounded portfolio risks and HAC test results are available in the [empirical summaries](reference/README.md#full-precision-empirical-summaries).

## Shared samples and computational checks

All methods within a simulation replication use the same generated observations. In the covariance experiment, all four methods use the same actual outer training/validation indices, and POET-TME and IPSN use those partitions for both shape and scale selection. Internal pilot and location estimation use only the corresponding training subsets.

The scripts check source, configuration, and sample identities before reusing completed checkpoints or aggregating results. Current source fingerprints, experiment settings, and result paths are listed in [validation_summary.json](validation_summary.json).

## Optional smoke check

From the repository root:

```sh
Rscript --vanilla supplement/install_dependencies.R
Rscript --vanilla supplement/smoke.R
```

The first command checks installed dependencies. The smoke check uses synthetic data and tests covariance and precision fits, matrix validity, shared samples, and POET-SS reuse. It does not require licensed empirical data or change the formal experiment settings. An optional `--report=PATH` writes a JSON report.
