# Historical manuscript reference tables

These files preserve the aggregate values in the manuscript snapshot associated with this code release. They are **historical results**, not outputs of a newly completed full run of the unified implementation. They are supplied for comparison, not as inputs to new estimator fits. Selected small regression checks matched the preceding implementation; those checks do not constitute a complete reproduction of the formal experiments.

## Simulation tables

The six CSV files in [`paper_tables/`](paper_tables/) contain only aggregate simulation results:

| File | Contents |
| --- | --- |
| `Table1_scatter.csv` | Scatter and factor-eigenpair errors, five methods, four scenarios |
| `Table2_covariance.csv` | Covariance errors, four methods, four scenarios |
| `Table3_precision.csv` | Precision errors, six methods, four scenarios |
| `Table4_factor_frequencies.csv` | ER/GR factor-number selection counts and frequencies |
| `TableS1_SS_hybrid.csv` | Supplementary POET-SS hybrid/scatter targets |
| `TableS2_SS_precision.csv` | Supplementary POET-SS precision targets |

Matrix tables summarize 100 replications per scenario. `mean` and `sd` are the replication mean and sample standard deviation, not the standard error of the mean. In Table 2, `n` is the number of replications contributing to that row, not the simulated sample size. Table 1 additionally retains the printed rounded values and the manuscript's bold markers. Table 4 reports 1,000 replications for each scenario, dimension, and selector; its `n` and `d` are the simulated sample size and dimension. No raw simulation observations or individual replication estimates are included here.

The covariance reference uses the manuscript's four-candidate covariance-Frobenius TME pilot and separate shape/scale selection, with the corresponding historical IPSN, FLW, and SAMPLE comparison results. The precision reference includes the FLW rerun with its fixed positive-definiteness adjustment. The unified code implements these intended table-specific procedures natively; the reference CSVs retain the historical experiment outputs rather than implying a new simultaneous full rerun.

## Empirical aggregates

The four CSV files in [`empirical/`](empirical/) preserve only the manuscript's annual or full-period portfolio-risk tables:

| File | Contents |
| --- | --- |
| `Table5_portfolio_risk_GR.csv` | Annual and full-period risk with the GR factor rule |
| `Table6_factor_sensitivity.csv` | Full-period risk for GR and fixed factor numbers 1, 2, and 3 |
| `TableS3_portfolio_risk_m2.csv` | Annual and full-period risk with two factors |
| `TableS4_portfolio_risk_m3.csv` | Annual and full-period risk with three factors |

Values retain their original printed rounding and significance-star strings. Stars reproduce the manuscript's one-sided HAC comparisons with POET-TME in the same factor setting. These aggregates alone do not permit recomputation of the tests. They contain no individual-security records, monthly portfolio weights, or daily portfolio returns. Required licensed inputs and their reconstruction are described in [the data documentation](../data_preparation/README.md).

The [table-to-code map](../TABLE_CODE_MAP.csv) identifies the profile and task for every table. Fresh outputs belong in `outputs/` or another explicitly chosen run directory, not in this historical reference directory.
