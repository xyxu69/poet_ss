# Manuscript reference tables

These files contain the aggregate simulation and portfolio results reported in the manuscript. The results were generated using the experiment implementations provided in this repository and can be used to check new runs. Estimator fits use the input observations; the aggregate tables are not fitting inputs.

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

The covariance reference uses identical observations and outer training/validation indices for all four methods in every replication. TME and IPSN select shape and radial scale on those same partitions, using angular likelihood and the held-out trace score, respectively. TME retains its four-candidate covariance-Frobenius internal pilot. FLW and SAMPLE retain Gaussian quasi-likelihood validation. A [publication-format LaTeX table](paper_tables/Table2_covariance.tex) reports means and sample standard deviations to two decimal places; bold means are determined before rounding. The precision reference incorporates the fixed positive-definiteness adjustment for FLW. These table-specific procedures are implemented in the unified code.

## Empirical aggregates

The five CSV files in [`empirical/`](empirical/) contain the manuscript's annual and full-period portfolio-risk results:

| File | Contents |
| --- | --- |
| `Table5_portfolio_risk_GR.csv` | Annual and full-period risk with the GR factor rule |
| `Table6_factor_sensitivity.csv` | Full-period risk for GR and fixed factor numbers 1, 2, and 3 |
| `TableS3_portfolio_risk_m1.csv` | Annual and full-period risk with one factor |
| `TableS4_portfolio_risk_m2.csv` | Annual and full-period risk with two factors |
| `TableS5_portfolio_risk_m3.csv` | Annual and full-period risk with three factors |

Values retain their original printed rounding and significance-star strings. Stars reproduce the manuscript's one-sided HAC comparisons with POET-TME in the same factor setting. These aggregates alone do not permit recomputation of the tests. They contain no individual-security records, monthly portfolio weights, or daily portfolio returns. Required licensed inputs and their reconstruction are described in [the data documentation](../data_preparation/README.md).

The [table-to-code map](../TABLE_CODE_MAP.csv) identifies the profile and task for every table. Save generated outputs in `outputs/` or another explicitly chosen run directory, keeping these manuscript reference values for comparison.
