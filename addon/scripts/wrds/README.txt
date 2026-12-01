Documented empirical input

These two modules are loaded once by the common load.R:
  documented_data.R         validates and reads the final daily data contract;
  documented_supplements.R  checks the explicit event ledger and its source evidence.

They define unique data functions. They do not replace estimators, tuning,
portfolio, or inference functions. All calculations use the shared R/ directory.
No database login, download, annual extraction, or historical source tree is
required. The complete local input is data/empirical/contract_documented/.

Use the project entry point:
  Rscript run.R --task=empirical --run --mode=audit-data --out=outputs/data_audit
  Rscript run.R --task=empirical --run --mode=portfolio --out=outputs/empirical

The first command checks all configured data without fitting a model. The
second runs the formal empirical calculations and can be expensive. Neither
command uses the archived reference results. Optional --months and --settings
restrict the requested calculation without changing estimator settings.

To independently rebuild paper tables from archived daily portfolio returns:
  Rscript run.R --task=empirical --run --mode=summary --out=outputs/reference_tables
Only this summary command uses reference/empirical/combined/. It does not
claim to have refitted or independently verified the fitted monthly weights.

Use raw decimal stock returns in the supplied contract. The data reader
subtracts daily rf once. Read data/empirical/README.txt for the terminal-return,
cash-continuation, WAMU, BIIB and Safeway valuation conventions and limits.
The data are for the user's internal use under the user's WRDS license.
