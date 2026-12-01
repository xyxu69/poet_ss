# Reconstructing the empirical inputs

## Scope and access

The empirical study uses daily stock observations from 1995–2023, with a 120-calendar-month training window and evaluation during 2005–2023. The original final input covered 7,300 trading dates and 1,230 historical index members; evaluation contained 228 months and 4,781 dates. These dimensions describe the original extraction, not a substitute for record-level validation.

Readers need authorized access to CRSP US equity CIZ data and historical index membership, relevant CRSP legacy tables, Compustat daily security data and reference tables, the CRSP/Compustat linking table, and the daily Fama–French risk-free series available through WRDS. Product permissions vary by institution. Authentication, MFA, subscription access and any vendor fees are the reader's responsibility; this repository does not supply credentials or bypass them.

The original vendor extraction date was **2026-11-24**. The WAMU reconstruction uses that later vendor vintage, not a preserved 2008 publication-time database snapshot. The query generator records the relation and column names used in the study. It has not been executed against a new WRDS session for this public release. Verify the current catalog before exporting; do not silently substitute a different CRSP file format or security universe.

The public release provides the computation and preparation rules, but not licensed observations or the authors' private source receipts. It therefore supports **conditional empirical reproduction**, not unconditional one-command recovery of the exact original data. The simulation branch is independent of these requirements.

## 1. Generate the export queries

From the repository root:

```text
Rscript scripts/data/write_export_queries.R --out=private/queries
```

This writes 51 read-only PostgreSQL `COPY ... TO STDOUT` queries and `query_manifest.csv`. It makes no connection. Run each query using your authorized WRDS connection and save an unmodified CSV, with its header, to the corresponding `csv_file` under `private/source/`. The manifest defines every filename; do not concatenate separate query results into a single file. Preserve header-only results for queries that return no rows.

For example, after independently configuring an authorized PostgreSQL connection service, the following command exports one year. Create the destination directory first; repeat for all manifest entries using your preferred client:

```sh
psql "service=wrds" -X -q -v ON_ERROR_STOP=1 -f private/queries/daily/daily_1995.sql > private/source/daily/daily_1995.csv
```

The service name is an example, not a supplied connection profile. Do not place credentials in the repository. Annual daily CSVs may instead be gzip-compressed, with names `daily_YYYY.csv.gz`; provide exactly one version of each year. Preserve empty database values separately from the literal CRSP string `NA`, which is a meaningful flag. Preserve decimal returns; do not subtract `rf` or convert them to percentages during export.

| Export group | Required sources and purpose |
| --- | --- |
| `daily/daily_1995.csv` through `daily/daily_2023.csv` | `crsp_a_stock.dsf_v2`, restricted to securities ever in `crsp_a_indexes.dsp500list_v2` during the study interval; includes return, price, previous-date, duration, missingness, delisting and distribution fields. |
| `membership.csv` | All overlapping historical membership intervals from `dsp500list_v2`; membership is not inferred from return availability. |
| `calendar.csv` | `crsp_a_stock.metaexchangecalendar`; the preparation code uses trading-day flags. |
| `rf.csv` | `date, rf` from `ff.factors_daily`, covering the complete calendar. |
| `delists_anymember.csv` | `crsp_a_stock.stkdelists`, for historical members and the study interval. |
| `metadata_columns.csv` | Relevant WRDS catalog metadata, for schema review. |
| `wamu_followup/` | Legacy daily observations and delisting records, CIZ delisting/security history, historical names, and available Compustat/CCM metadata. |
| `wamu_compustat/` | `comp.secd`, `comp.security`, `crsp_a_ccm.ccmxpf_linktable`, and reference metadata. |
| `wamu_lookups/` | Compustat price-status and exchange reference definitions. |
| `event_identity_lookups/` | Exchange reference definitions and historical Safeway security names. |
| `focused_76149/` | Focused Safeway CIZ daily and delisting records around the merger. |

The focused SQL uses the reviewed security identifiers and event windows. It contains selection criteria, not the query results. The source checks intentionally verify issue identity and overlapping observations before accepting the supplementary returns.

## 2. Review the event evidence

Three situations require explicit evidence and valuation conventions in addition to the base CIZ panels:

| Event | Required evidence and reconstruction |
| --- | --- |
| WAMU, 2008-09-29 and 2008-09-30 | Obtain the focused CRSP, Compustat and CCM exports. Verify the same common issue, dated identity link, OTC observations, currency, price status, volume and adjustment factors. The code forms a total-return index from adjusted prices and total-return factors and checks the overlapping CRSP observations. It does not assume that all off-exchange missing returns are zero. |
| BIIB, 2020-11-06 halt and 2020-11-09 resumption | Review the dated halt evidence and the CIZ previous-price date/duration/missingness records. The benchmark marks the halt day at the last available price and retains the source cumulative return on resumption. This is a valuation convention, not evidence of halt-day tradability. |
| Safeway, 2015-01-30 | Review the focused CIZ records and issuer's merger-date announcement. The final value uses cash consideration plus the contemporaneously disclosed tax fair values of nontransferable CVRs. These are valuation amounts, not an executable cash price or later realized payouts. This date is the final evaluation day of its month, so the CVR value is not reinvested later within that month. |

The BIIB evidence is [OCC information memo 47809](https://infomemo.theocc.com/infomemos?number=47809), dated 2020-11-06; it documents the halt and use of the previous day's available price for options-expiration processing. The study adopts a last-mark stock-valuation convention separately; the OCC memo does not establish an investable daily rebalancing strategy.

The Safeway components are disclosed in the [issuer's merger-completion exhibit](https://www.sec.gov/Archives/edgar/data/86144/000119312515027415/d861016dex991.htm). The supplied builder contains those public announcement values and their source links. The underlying CRSP observations and derived event ledger are not included in the repository.

Create your reviewed halt-rule CSV privately, using the header in [`data/schema/valuation_rules.template.csv`](../data/schema/valuation_rules.template.csv). For the study's BIIB group, the security identifier is `perm_76841`, the previous-price date is 2020-11-05, the halt interval is 2020-11-06, and resumption is 2020-11-09. Record the evidence ID/URL and the 2020-11-06 evidence and rule-known dates after checking the source. The original group ID is `BIIB_NASDAQ_HALT_20201106`. A header-only template is intentionally insufficient to rebuild the contract.

The unchanged audits contain assertions about the reviewed original records, including link dates, source flags and the Safeway previous-price basis. A newer vendor extraction may fail these assertions or differ elsewhere. Investigate the source and disclose any revised data version; do not weaken an audit, invent an observation or label a new download as the original snapshot merely to obtain a pass.

## 3. Build and audit locally

In addition to the project dependencies, preparation requires R packages `data.table`, `jsonlite` and `digest`. `R.utils` is optional for faster gzip reading; the preparation function has a base-R gzip fallback.

```text
Rscript scripts/data/rebuild_contract.R --source=private/source --out=private/rebuild --extraction-date=YYYY-MM-DD --valuation-rules=private/valuation_rules.csv
```

Replace `YYYY-MM-DD` with your actual acquisition date. Use a new or empty output directory. This script performs no database queries and fits no estimator. It:

1. checks the expected export files and records their local hashes;
2. builds the original CIZ return/quality panels and source-based terminal records;
3. creates the explicit halt-valuation contract while preserving the original panel;
4. validates and materializes the source-backed WAMU/Safeway additions;
5. invokes the shared empirical data audit for all configured months.

The three preparation functions are retained from the reviewed research pipeline. The new wrapper provides portable paths and local receipts instead of relying on the authors' private download/transport logs. A generated receipt certifies the identities of the **local files supplied to that run**; it does not certify the original vendor snapshot, successful network transfer from WRDS, or independent authentication of their economic contents. Keep your own query logs, extraction date and source checks.

If successful, `private/rebuild/contract_documented/` is the final contract and `private/rebuild/audit/` contains coverage, event and missingness checks. `rebuild_status.json` explicitly records that exact identity with the original snapshot has not been certified. Do not run the empirical models if unresolved selected returns or source checks remain.

## 4. Use the contract privately

Copy the complete audited `contract_documented/` directory to `data/empirical/contract_documented/`, retaining its manifests, original panels, ledgers and `supplement_sources/` together. These files must remain outside version control. Then use:

```text
Rscript run.R --task=empirical --run --mode=audit-data --out=outputs/empirical_data_audit
Rscript run.R --task=empirical --run --mode=portfolio --out=outputs/empirical
```

The second command performs the expensive empirical fits. Historical-summary mode also needs a complete private set of daily portfolio returns and is not available from the public repository alone. A source/dependency `--check` is not a data-audit or a completed empirical run.

## Financial-data conventions

The complete prior 120-calendar-month membership window and usable training observations determine the monthly universe; future test returns do not select stocks. The code subtracts daily `rf` once from raw decimal stock returns. Unknown missing returns cause an error. CRSP CIZ terminal returns are already in `DlyRet`; legacy `DLRET` is not added again. Only verified terminal valuations permit the associated target sleeve to continue in cash for the remainder of the month, with raw return `rf` and excess return zero.

The quality rules distinguish one-trading-day returns from multiperiod returns using the [CRSP duration definitions](https://www.crsp.org/wp-content/uploads/appendix/FlagType_RD.html), and preserve the literal `NA` status according to the [CRSP missing-return definitions](https://www.crsp.org/wp-content/uploads/appendix/FlagType_RM.html).

Monthly estimated weights are treated as fixed daily target weights, with short positions allowed and no transaction costs. The documented event marks define a frictionless risk benchmark. They do not reconstruct actual execution, settlement, financing, halted-security trading or monthly buy-and-hold wealth.
