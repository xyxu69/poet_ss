# Preparing the empirical data

These supplementary scripts prepare licensed inputs for `empirical.R`. The shared estimators, data audit and configuration are in the root `common.R`; preparation does not introduce another implementation or fit any model.

The original study used the WRDS vendor data acquired on **2026-11-24**, covering 1995–2023. Empirical evaluation covers 2005–2023 with a 120-month training window. A new extraction can differ from that historical vendor vintage. These scripts reconstruct the documented rules; they cannot recover an unavailable historical database snapshot from public information alone.

## Obtain the exports

Authorized access is required to CRSP CIZ daily equities, historical S&P 500 membership, relevant CRSP legacy tables, Compustat daily securities and reference tables, CRSP/Compustat linking, and the daily Fama–French risk-free series. A WRDS account does not necessarily include every product. Authentication and product permissions are managed by the reader; no credentials or connection profiles are supplied.

```text
Rscript supplement/data_preparation/write_export_queries.R --out=private/queries
```

This generates 51 read-only PostgreSQL `COPY ... TO STDOUT` queries and `query_manifest.csv`, without connecting to WRDS. Use your authorized client to run each query and save its CSV, including the header, under `private/source/` at the corresponding `csv_file` path. Keep header-only results for empty tables. The queries preserve the relation/column names used in the study; check your current vendor catalog before executing them.

The manifest covers:

- 29 annual daily CIZ exports, restricted to securities ever in the historical index during the study interval;
- membership, market calendar, risk-free series, historical-member delisting records, and catalog metadata;
- five focused evidence bundles: `wamu_followup`, `wamu_compustat`, `wamu_lookups`, `event_identity_lookups`, and `focused_76149`.

Annual files may be CSV or `.csv.gz`, with exactly one version per year. Preserve empty cells separately from the literal CRSP string `NA`. Keep raw decimal returns: do not convert to percentages, subtract the risk-free return or add legacy `DLRET` during export.

## Review the special events

| Event | Evidence and convention |
| --- | --- |
| WAMU, 2008-09-29/30 | Obtain the focused CRSP/Compustat/CCM exports. The checks establish the same issue, dated linkage, price basis, adjustments and agreement over overlapping observations before calculating the OTC total returns. The study uses the 2026-11-24 vendor vintage, not a preserved 2008 publication-time snapshot. |
| BIIB, 2020-11-06/09 | Review the dated halt and original previous-date/duration records. The benchmark uses the last available mark during the halt and preserves the cumulative source return on resumption; it does not assert halt-day tradability. |
| Safeway, 2015-01-30 | Review focused CIZ records and the issuer's contemporaneous disclosure. Terminal valuation includes cash plus disclosed tax fair values of nontransferable CVRs, not later actual payouts or an executable cash price. This was the last evaluation day of its month. |

The public sources are [OCC memo 47809](https://infomemo.theocc.com/infomemos?number=47809) for the BIIB halt and [Safeway's merger-completion exhibit](https://www.sec.gov/Archives/edgar/data/86144/000119312515027415/d861016dex991.htm) for the contemporaneous consideration. The last-mark portfolio convention is a separate modeling choice; the OCC memo concerns options-expiration processing.

Create the reviewed halt-rule CSV privately using [the header-only template](schema/valuation_rules.template.csv). For the study's BIIB group, the identifier is `perm_76841`, previous-price date 2020-11-05, halt date 2020-11-06, resumption 2020-11-09, group ID `BIIB_NASDAQ_HALT_20201106`, and evidence/rule-known date 2020-11-06. Verify the linked evidence before supplying these fields. A header-only template cannot rebuild the contract.

The unchanged audits contain assertions about the original reviewed records, including source flags, link dates and the Safeway previous-price basis. A fresh vintage may fail those checks or differ elsewhere. Investigate and disclose the new data version instead of deleting assertions to obtain a pass.

## Build and audit locally

Preparation requires R packages `data.table`, `jsonlite` and `digest`, plus the project dependencies. `R.utils` optionally accelerates gzip reading; a base-R fallback exists.

```text
Rscript supplement/data_preparation/rebuild_contract.R --source=private/source --out=private/rebuild --extraction-date=YYYY-MM-DD --valuation-rules=private/valuation_rules.csv
```

Use your actual acquisition date and a new output directory. This command builds the original CIZ contract, preserves it while applying the reviewed halt and external-source adjustments, then runs the common full-period data audit. It does not query a database or fit an estimator. The three builder functions are unchanged from the reviewed pipeline.

Generated receipts record the identity of your local files, not independent network-transfer verification or authenticity of the original 2026-11-24 snapshot. Keep your query logs and evidence. A successful run writes `contract_documented/`, `audit/`, and a status file explicitly declining to certify exact original-snapshot identity.

Place the complete audited contract at `data/empirical/contract_documented/` before running the root `empirical.R`. Preserve the original panels, manifests, event ledgers and indexed evidence together; a wide return CSV alone is insufficient. See [the contract schema](schema/CONTRACT.md). Run the empirical entry's data-audit mode before the expensive portfolio fits; source/dependency checks alone do not validate data.

The monthly universe uses the complete prior 120-month membership window and usable training observations, without screening on future returns. Daily `rf` is subtracted once. Unknown missing values remain errors. Verified CIZ terminal returns are counted once, with the corresponding target sleeve in cash thereafter for the rest of the month. The fixed daily target weights, absence of transaction costs and documented event marks define a frictionless risk benchmark, not actual trade/settlement or buy-and-hold reconstruction.
