# Manuscript reference tables

These files contain the aggregate simulation and portfolio results reported in the manuscript. The results were generated using the experiment implementations provided in this repository. Estimator fits use the input observations; the aggregate tables are not fitting inputs.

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

Matrix tables summarize 100 replications per scenario. `mean` and `sd` are the replication mean and sample standard deviation, not the standard error of the mean. In Table 2, `n` is the number of replications contributing to that row, not the simulated sample size. Table 1 additionally retains the printed rounded values and the manuscript's bold markers. Table 4 reports 1,000 replications for each scenario, dimension, and selector; its `n` and `d` are the simulated sample size and dimension. Individual simulation errors and factor-number selections are provided below. Raw observations and fitted matrices are not included.

The covariance reference uses identical observations and outer training/validation indices for all four methods in every replication. TME and IPSN select shape and radial scale on those same partitions, using angular likelihood and the held-out trace score, respectively. TME retains its four-candidate covariance-Frobenius internal pilot. FLW and SAMPLE retain Gaussian quasi-likelihood validation. A [publication-format LaTeX table](paper_tables/Table2_covariance.tex) reports means and sample standard deviations to two decimal places; bold means are determined before rounding. The precision reference incorporates the fixed positive-definiteness adjustment for FLW. These table-specific procedures are implemented in the unified code.

## Individual simulation results

The CSV files in [`replications/`](replications/) contain the individual simulation results underlying the manuscript tables:

| File | Contents | Rows |
| --- | --- | ---: |
| [scatter_replications.csv](replications/scatter_replications.csv) | Table 1 errors: four scenarios, 100 replications, five methods and five criteria. | 10,000 |
| [covariance_replications.csv](replications/covariance_replications.csv) | Table 2 errors: four scenarios, 100 replications, four methods and three criteria. | 4,800 |
| [precision_replications.csv](replications/precision_replications.csv) | Individual errors underlying Tables 3, S1 and S2. | 18,800 |
| [factor_selections.csv](replications/factor_selections.csv) | Table 4 ER/GR selections: four scenarios, four dimensions and 1,000 replications per setting. | 32,000 |
| [covariance_scenarioIII_paired_summary.csv](replications/covariance_scenarioIII_paired_summary.csv) | Scenario III paired mean differences and Monte Carlo standard errors for maximum and spectral covariance errors. | 2 |

The scenario labels `normal`, `t4`, `t2.2`, and `mixture` correspond to Scenarios I–IV. Matrix-error files use `task, scenario, method, replication, n, d, m, target, metric, value`. The `TME` and `SS` method labels denote POET-TME and POET-SS. In the precision file, `precision`, `hybrid_scatter`, and `hybrid_precision` correspond to Tables 3, S1, and S2. The supplementary precision rows reuse the same SS fit as the main table and evaluate its supplementary target.

For each matrix-error group, `mean` and `sd` are the mean and sample standard deviation over its 100 replications. In the factor file, `estimated_m` is the selected number and `correct` is one when it equals `true_m`; Table 4 frequencies count each selected number over 1,000 replications.

For the Scenario III paired summary, observations are paired by replication and differences are POET-TME minus IPSN. `mean_difference` is their mean, `sd_difference` their sample standard deviation, and `mc_standard_error = sd_difference / sqrt(n)`, with `n = 100` paired replications. A positive mean difference indicates a larger mean error for POET-TME.

## Empirical aggregates

The five table-format CSV files in [`empirical/`](empirical/) contain the manuscript's annual and full-period portfolio-risk results:

| File | Contents |
| --- | --- |
| `Table5_portfolio_risk_GR.csv` | Annual and full-period risk with the GR factor rule |
| `Table6_factor_sensitivity.csv` | Full-period risk for GR and fixed factor numbers 1, 2, and 3 |
| `TableS3_portfolio_risk_m1.csv` | Annual and full-period risk with one factor |
| `TableS4_portfolio_risk_m2.csv` | Annual and full-period risk with two factors |
| `TableS5_portfolio_risk_m3.csv` | Annual and full-period risk with three factors |

The table-format files retain their printed rounding and significance-star strings. Stars report the manuscript's one-sided HAC comparisons with POET-TME in the same factor setting. Required licensed inputs and their reconstruction are described in [the data documentation](../data_preparation/README.md).

### Full-precision empirical summaries

The following files retain the stored numerical precision of the portfolio-risk and test results underlying Tables 5, 6, and S3–S5:

| File | Contents | Rows |
| --- | --- | ---: |
| [annualized_risk.csv](empirical/annualized_risk.csv) | Annualized risks, observation counts, and annualization factors. | 560 |
| [hac_tests.csv](empirical/hac_tests.csv) | Log variance ratios, HAC standard errors, test statistics, one-sided p-values, significance stars, and HAC settings. | 480 |

Both files cover `factor_setting = GR, 1, 2, 3`: the GR factor rule or a fixed number of factors. `period` identifies a year from 2005 to 2023 or the full sample `2005-01-03_2023-12-29`; `pooled = TRUE` denotes the full sample. All results use excess returns. EW is independent of the factor setting and is repeated for completeness.

In `annualized_risk.csv`, `annualized_risk` is expressed as a decimal and equals the sample standard deviation multiplied by `sqrt(annualizer)`. `n_days` is the observation count; `annualizer` is that year's trading-day count for annual rows and 252 for the full sample.

In `hac_tests.csv`, `reference = TME` denotes POET-TME, compared with each of the other six methods under the same factor setting and period. `log_variance_ratio` is log variance of the reference minus log variance of the competitor; `statistic` divides this difference by `standard_error`. The one-sided alternative is lower risk for the reference. Stars use p-value thresholds 0.05, 0.01, and 0.001 for `*`, `**`, and `***`. `hac_kernel`, `hac_lag`, and `bandwidth_rule` record the Bartlett HAC settings.

These are method-and-period summaries. They provide the unrounded results behind the printed tables; recomputing risks and HAC standard errors requires the underlying portfolio-return series.

The [table-to-code map](../TABLE_CODE_MAP.csv) identifies the profile and task for every table. Save new outputs in `outputs/` or another explicitly chosen run directory.
