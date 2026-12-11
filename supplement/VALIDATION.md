# Computational validation

The simulation and portfolio experiments have completed, and the reported results have been checked against the manuscript tables. The public scripts implement the validated procedures and experiment settings.

## Completed experiments

| Experiment | Completed runs and result checks |
| --- | --- |
| Scatter estimation | All four scenarios, with 100 replications per scenario. All 200 printed mean and standard-deviation values in Table 1 agree with the completed results. |
| Covariance estimation | All four scenarios, with 100 replications per scenario: 400 cases and 1,600 method fits. All 4,800 individual errors, selected parameters, and the 96 mean and standard-deviation values in Table 2 agree. The covariance-loss diagnostics reported in the manuscript also agree. |
| Precision estimation | All four scenarios, with 100 replications per scenario. All 18,800 individual error values and the 376 printed mean and standard-deviation values across Tables 3, S1, and S2 agree. Table 3 bold markers and the shared POET-SS fit and tuning for Table S2 were checked. |
| Factor-number selection | All four scenarios and four dimensions, with 1,000 replications per setting. The 160 reported frequency values agree with the completed ER/GR selection records. |
| Portfolio analysis | All 228 months and 4,781 trading days are covered. All 588 printed risk values and significance-star strings in Tables 5, 6, and S3–S5 agree with the formal portfolio and HAC-test aggregates. |

## Shared samples and computational checks

All methods within a simulation replication use the same generated observations. In the covariance experiment, all four methods use the same actual outer training/validation indices, and POET-TME and IPSN use those partitions for both shape and scale selection. Internal pilot and location estimation use only the corresponding training subsets.

Additional checks cover numerical agreement of the implementation, parallel execution, completed-checkpoint reuse, aggregation, source and sample identities, and rejection of inconsistent records. Detailed counts, settings, and source hashes are recorded in [validation_summary.json](validation_summary.json).

## Optional smoke check

From the repository root:

```sh
Rscript --vanilla supplement/install_dependencies.R
Rscript --vanilla supplement/smoke.R
```

The first command checks installed dependencies. The smoke check uses synthetic data and tests covariance and precision fits, matrix validity, shared samples, and POET-SS reuse. It does not require licensed empirical data or change the formal experiment settings. An optional `--report=PATH` writes a JSON report.
