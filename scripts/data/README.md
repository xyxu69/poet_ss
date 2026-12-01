# Data preparation scripts

Read [DATA.md](../../docs/DATA.md) before using these scripts. They contain no credentials and do not download data or run portfolio estimators.

- `write_export_queries.R`: writes 51 read-only SQL queries and their output filenames. It does not connect to WRDS.
- `rebuild_contract.R`: consumes the reader's licensed exports and reviewed halt rule, builds local contracts, then runs the existing shared data audit. `--help` lists arguments.
- `build_wrds_contract.R`, `apply_valuation_adjustments.R`, `build_documented_contract.R`: original reviewed preparation functions, preserved without changes to their source-data rules.

The wrapper's local file receipts are distinct from the authors' original transport-verification records. A successful local build is not a certificate of identity with the 2026-11-24 vendor snapshot. No original stock panels, per-security ledgers or private receipts are distributed here.
