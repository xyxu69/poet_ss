# Empirical contract schema

This is a schema description, not an included dataset. The native reader is `addon/scripts/wrds/documented_data.R`; detailed source checks are in `documented_supplements.R` and `R/wrds_empirical.R`. Obtain and reconstruct private inputs as described in [DATA.md](../../docs/DATA.md).

Panel files have an ISO `date` column followed by the same ordered asset columns named `perm_<CRSP PERMNO>`. Dates and asset columns must align exactly. Returns are raw decimals; empty CSV cells represent missing values. Do not replace missing values with zero. The study's historical dimensions were 7,300 by 1,230 before the date column; fresh-vintage agreement in dimensions does not prove observation equality.

| Filename | Required contents |
| --- | --- |
| `documented_anymember_returns.csv` | Final raw-return panel, including only the explicitly validated valuation/supplement changes. |
| `raw_ciz_unadjusted_returns.csv` | Preserved original CIZ raw-return panel, used to verify every changed observation. |
| `daily_return_validity.csv` | Aligned final quality panel: ordinary accepted daily observation `1`, separately validated terminal observation `2`, unusable observation `0`, and absent entries left missing. |
| `original_ciz_return_validity.csv` | Aligned quality panel before event changes. |
| `calendar.csv` | `date`; independent, unique, increasing trading calendar. |
| `risk_free.csv` | `date, rf`; decimal risk-free returns covering the calendar. |
| `membership.csv` | `asset, start, ending`; historical intervals, with an open end allowed. |
| `known_inactive.csv` | `asset, inactive_from, known_date, evidence_id`; documented permanent cessation, not an inferred temporary halt. |
| `terminal_events.csv` | `asset, payoff_date, payoff_return, terminal_verified, source_id, liquidation_convention`. The payoff return matches the final panel on its source date; it is not added a second time. |
| `valuation_rules.csv` | Reviewed halt groups using the accompanying header-only template. |
| `valuation_adjustments.csv` | `group_id, asset, date, action, source_raw_return, valuation_raw_return, source_quality, valuation_quality, previous_price_date, source_duration_flag, evidence_id, evidence_url, evidence_date, rule_known_date`. |
| `external_supplements.csv` | `asset, date, action, source_raw_return, supplement_raw_return, source_quality, supplement_quality, evidence_date, information_basis, source_id, interpretation`. |
| `source_manifest.json` | Contract identity and declared source/valuation conventions, described below. |
| `supplement_sources/FILES_SHA256.csv` | `path, bytes, sha256` for each retained source-evidence file; `path` is relative to `supplement_sources/`, with no parent traversal. |
| `supplement_sources/` | Reader-obtained evidence exports for the five focused bundles, plus the public-announcement component file created by the builder. All indexed files must be retained. |

Preparation also retains `raw_source_provenance.csv`, `delisting_review.csv`, `source_flag_counts.csv`, `source_unusable_rows.csv` and `source_delisting_daily_rows.csv`. They are private audit records, not public example inputs.

The final manifest declares `schema="wrds_documented_daily_v2"`, `return_units="decimal"`, `rf_units="decimal"`, `return_convention="CIZ_with_documented_valuation_and_external_sources"`, and `terminal_policy="verified_final_valuation_then_cash"`. It records the actual extraction date, source table names, event-valuation policies, the original-panel MD5, and the current evidence-index SHA256. Generate these fields from the supplied build functions; do not copy an old digest onto changed data.

The original panels, changes, events, evidence index and source files are all checked together. Supplying only a wide return CSV, or simply relabeling an old CSV as this contract, is insufficient.
